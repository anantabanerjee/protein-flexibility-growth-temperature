"""Ortholog test: does the Tm of the same protein (ortholog) track growth temperature across species?

Step 1  Annotation. UniProt REST (rest.uniprot.org) gives, per accession, KEGG gene ids (xref_kegg)
        and eggNOG ids (xref_eggnog). The UniProt field "xref_ko" does not exist (API returns 400),
        so KO ids come from the KEGG link table (rest.kegg.jp/link/ko/<org prefix>), keyed by the
        KEGG gene ids that UniProt returned. Raw responses are cached in data/uniprot_cache/.
Step 2  Groups by KO (main) and by eggNOG (sensitivity). Per (group, species): median Tm, n copies.
Step 3  Per-group slopes, pooled slope with bootstrap CI, slope-SD null, pairwise Spearman,
        two-way additive model, extreme groups, ribosomal comparison.

Outputs: data/ortholog_tm.csv (KO), data/ortholog_tm_eggnog.csv, data/ortholog_summary.csv,
         data/ortholog_slopes.csv, figures/ortholog_margin.png
Run with: ../.venv/bin/python -I orthologs.py
"""
import glob
import itertools
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
MELT = os.path.join(DATA, "meltome")
CACHE = os.path.join(DATA, "uniprot_cache")
FIG = os.path.join(ROOT, "figures")
MELT_FILES = ["train_promelt_seq.csv", "val_promelt_seq.csv", "test_promelt_seq.csv"]
MARGIN_METHOD = "Meltome/TPP"
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_FIELDS = "accession,gene_primary,protein_name,length,xref_kegg,xref_eggnog"
KEGG_LINK = "https://rest.kegg.jp/link/ko/{}"
PAUSE = 0.5
BATCH = 100
MIN_COVERAGE = 0.30
MIN_SPECIES = 5
MIN_SPECIES_TOP = 6
BACT_MIN_SPECIES = 3  # bacteria-only set has at most 4 species with KO coverage; 5 is impossible
LOW_T, HIGH_T = 30, 54
N_BOOT = 2000
N_SHUF = 500
SEED = 0
EXCLUDE_BACT = ["Saccharomyces cerevisiae", "Picrophilus torridus"]
SUMMARY = []  # (grouping, analysis, metric, value)


def rec(grouping, analysis, metric, value):
    SUMMARY.append((grouping, analysis, metric, value))


def http_get(url, params=None, tries=6):
    full = url + ("?" + urllib.parse.urlencode(params) if params else "")
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(full, headers={"User-Agent": "ortholog-test/0.1 (research script)"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8")
        except urllib.error.HTTPError as e:
            last = e
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(2 ** k)
                continue
            raise RuntimeError(f"HTTP {e.code} for {full[:120]}: {e.read()[:200]!r}") from e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
            time.sleep(2 ** k)
    raise RuntimeError(f"gave up after {tries} tries: {last}")


def load_meltome(species):
    frames = [pd.read_csv(os.path.join(MELT, f), usecols=["ProteinID", "Organism", "Tm", "Method"])
              for f in MELT_FILES]
    d = pd.concat(frames, ignore_index=True)
    d = d[(d.Method == MARGIN_METHOD) & d.Tm.notna() & d.Organism.isin(species)].copy()
    print(f"Meltome/TPP rows for analysed species: {len(d)}; duplicate ProteinID: {d.ProteinID.duplicated().sum()}")
    return d.reset_index(drop=True)


def fetch_uniprot(accs):
    os.makedirs(CACHE, exist_ok=True)
    with open(os.path.join(CACHE, "accessions.txt"), "w") as fh:
        fh.write("\n".join(accs) + "\n")
    for k in range(0, len(accs), BATCH):
        path = os.path.join(CACHE, f"uniprot_{k // BATCH:04d}.tsv")
        if os.path.exists(path):
            continue
        q = "accession:(" + " OR ".join(accs[k:k + BATCH]) + ")"
        txt = http_get(UNIPROT_URL, {"query": q, "format": "tsv", "fields": UNIPROT_FIELDS, "size": 500})
        with open(path, "w") as fh:
            fh.write(txt)
        time.sleep(PAUSE)
    frames = [pd.read_csv(p, sep="\t", dtype=str) for p in sorted(glob.glob(os.path.join(CACHE, "uniprot_*.tsv")))]
    ann = pd.concat(frames, ignore_index=True)
    print(f"UniProt rows returned: {len(ann)}; unique entries: {ann.Entry.nunique()}")
    return ann


def fetch_kegg(prefixes):
    ko_map, failed = {}, {}
    for p in sorted(prefixes):
        path = os.path.join(CACHE, f"kegg_link_{p}.tsv")
        if not os.path.exists(path):
            try:
                txt = http_get(KEGG_LINK.format(p), tries=4)
                with open(path, "w") as fh:
                    fh.write(txt)
            except RuntimeError as e:
                failed[p] = str(e)[:160]
            time.sleep(PAUSE)
            if p in failed:
                continue
        with open(path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) == 2 and parts[1].startswith("ko:"):
                    ko_map.setdefault(parts[0], set()).add(parts[1][3:])
    print(f"KEGG prefixes queried: {len(prefixes)}; failed: {failed if failed else 'none'}; "
          f"genes with KO: {len(ko_map)}")
    return ko_map


def tokens(x, sep=";"):
    if not isinstance(x, str):
        return []
    return [t.strip() for t in x.split(sep) if t.strip()]


def mode_name(s):
    c = Counter(v for v in s if isinstance(v, str) and v)
    return sorted(c, key=lambda n: (-c[n], n))[0] if c else ""


def build_long(prot, col):
    rows = [(k, r.Organism, r.ProteinID, r.Tm, r.pname) for r in prot.itertuples() for k in getattr(r, col)]
    L = pd.DataFrame(rows, columns=["group", "species", "acc", "Tm", "pname"])
    return L.groupby(["group", "species"]).agg(
        Tm=("Tm", "median"), n_copies=("acc", "size"), protein_name=("pname", mode_name)).reset_index()


def filter_groups(agg, species_set, growth, min_sp=MIN_SPECIES):
    a = agg[agg.species.isin(species_set)].copy()
    a["growth_T"] = a.species.map(growth)
    s = a.groupby("group").agg(n_sp=("species", "nunique"), gmin=("growth_T", "min"), gmax=("growth_T", "max"))
    keep = s.index[(s.n_sp >= min_sp) & (s.gmin <= LOW_T) & (s.gmax >= HIGH_T)]
    return a[a.group.isin(keep)].copy()


def slopes_mat(Y, x, P):
    Pf = P.astype(float)
    Y0 = np.nan_to_num(Y)
    n = Pf.sum(1)
    xb = (Pf * x).sum(1) / n
    yb = (Y0 * Pf).sum(1) / n
    dx = (x[None, :] - xb[:, None]) * Pf
    dy = (Y0 - yb[:, None]) * Pf
    return (dx * dy).sum(1) / (dx * dx).sum(1)


def pooled_slope(Y, x, P, rng):
    groups = [(x[P[g]], Y[g, P[g]]) for g in range(Y.shape[0])]

    def b_from(idx):
        xs = np.concatenate([groups[g][0] for g in idx])
        ys = np.concatenate([groups[g][1] for g in idx])
        lab = np.repeat(np.arange(len(idx)), [len(groups[g][0]) for g in idx])
        n = np.bincount(lab)
        mx = np.bincount(lab, xs) / n
        my = np.bincount(lab, ys) / n
        dx = xs - mx[lab]
        dy = ys - my[lab]
        return (dx * dy).sum() / (dx * dx).sum()

    G = len(groups)
    b = b_from(range(G))
    boot = np.array([b_from(rng.integers(0, G, G)) for _ in range(N_BOOT)])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return b, lo, hi


def two_way(Y, P):
    cells = np.argwhere(P)
    y = Y[P]
    gi, si = cells[:, 0], cells[:, 1]
    Xg = np.eye(Y.shape[0])[gi]
    Xs = np.eye(Y.shape[1])[si][:, 1:]  # drop first species column: full rank with group dummies

    def within_ss(lab):
        n = np.bincount(lab)
        m = np.bincount(lab, y) / n
        return float(((y - m[lab]) ** 2).sum())

    sst = float(((y - y.mean()) ** 2).sum())
    only_g = within_ss(gi)  # residual SS with group intercepts only
    only_s = within_ss(si)  # residual SS with species intercepts only
    X = np.hstack([Xg, Xs])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - X @ beta
    full = float(r @ r)
    return {"species": (only_g - full) / sst, "group": (only_s - full) / sst, "residual": full / sst}


def analyze(M, growth, grouping, setname, names):
    S = list(M.columns)
    x = np.array([growth[s] for s in S], dtype=float)
    Y = M.values.astype(float)
    P = ~np.isnan(Y)
    sl = slopes_mat(Y, x, P)
    n_sp = P.sum(1)
    tag = f"{grouping}/{setname}"
    q10, q25, q50, q75, q90 = np.percentile(sl, [10, 25, 50, 75, 90])
    rec(grouping, setname, "n_species_in_set", len(S))
    rec(grouping, setname, "n_groups", len(sl))
    rec(grouping, setname, "a_slope_median", q50)
    rec(grouping, setname, "a_slope_mean", sl.mean())
    rec(grouping, setname, "a_slope_p10", q10)
    rec(grouping, setname, "a_slope_p25", q25)
    rec(grouping, setname, "a_slope_p75", q75)
    rec(grouping, setname, "a_slope_p90", q90)
    rec(grouping, setname, "a_frac_below_0.5", float(np.mean(sl < 0.5)))
    rec(grouping, setname, "a_frac_above_1.2", float(np.mean(sl > 1.2)))

    rng = np.random.default_rng(SEED)
    b, lo, hi = pooled_slope(Y, x, P, rng)
    rec(grouping, setname, "b_pooled_slope", b)
    rec(grouping, setname, "b_ci95_low", lo)
    rec(grouping, setname, "b_ci95_high", hi)

    obs_sd = sl.std(ddof=1)
    rng = np.random.default_rng(SEED)
    null_sd = np.empty(N_SHUF)
    for it in range(N_SHUF):
        Ys = Y.copy()
        for j in range(Y.shape[1]):
            idx = np.where(P[:, j])[0]
            Ys[idx, j] = rng.permutation(Y[idx, j])
        null_sd[it] = slopes_mat(Ys, x, P).std(ddof=1)
    p_emp = (np.sum(null_sd >= obs_sd) + 1) / (N_SHUF + 1)
    rec(grouping, setname, "c_sd_observed", obs_sd)
    rec(grouping, setname, "c_sd_null_mean", null_sd.mean())
    rec(grouping, setname, "c_p_empirical", p_emp)

    rho = pd.DataFrame(np.nan, index=S, columns=S)
    for a_, b_ in itertools.combinations(range(len(S)), 2):
        both = P[:, a_] & P[:, b_]
        r = stats.spearmanr(Y[both, a_], Y[both, b_]).correlation if both.sum() >= 3 else np.nan
        rho.iloc[a_, b_] = rho.iloc[b_, a_] = r
        rec(grouping, setname, f"d_spearman[{S[a_]}|{S[b_]}]", r)
        rec(grouping, setname, f"d_shared_groups[{S[a_]}|{S[b_]}]", int(both.sum()))
    off = rho.values[np.triu_indices(len(S), 1)]
    rec(grouping, setname, "d_spearman_median", float(np.nanmedian(off)))
    shares = two_way(Y, P)
    rec(grouping, setname, "d_var_share_species", shares["species"])
    rec(grouping, setname, "d_var_share_group", shares["group"])
    rec(grouping, setname, "d_var_share_residual", shares["residual"])

    df = pd.DataFrame({"group": M.index, "protein_name": [names.get(g, "") for g in M.index],
                       "n_species": n_sp, "slope": sl})
    thr = MIN_SPECIES_TOP if setname == "all" else BACT_MIN_SPECIES
    top = df[df.n_species >= thr].sort_values("slope")
    low15 = top.head(15).group.tolist()
    high15 = top.tail(15).group.tolist()[::-1]
    df["extreme"] = np.where(df.group.isin(low15), "lowest15", np.where(df.group.isin(high15), "highest15", ""))
    df["ribosomal"] = df.protein_name.str.contains("ribosomal", case=False, na=False)
    rec(grouping, setname, "e_extreme_min_species", thr)
    rec(grouping, setname, "e_n_groups_extreme_pool", len(top))
    rib = df[df.ribosomal].slope.values
    oth = df[~df.ribosomal].slope.values
    mw = stats.mannwhitneyu(rib, oth, alternative="two-sided") if len(rib) >= 1 else None
    rec(grouping, setname, "e_ribosomal_n", len(rib))
    rec(grouping, setname, "e_ribosomal_median_slope", float(np.median(rib)) if len(rib) else np.nan)
    rec(grouping, setname, "e_other_median_slope", float(np.median(oth)))
    rec(grouping, setname, "e_ribosomal_mannwhitney_p", float(mw.pvalue) if mw is not None else np.nan)

    print(f"\n=== {tag}: {len(sl)} groups, {len(S)} species: {S}")
    print(f"a) slopes: median {q50:.3f}, mean {sl.mean():.3f}, p10 {q10:.3f}, p25 {q25:.3f}, p75 {q75:.3f}, "
          f"p90 {q90:.3f}; <0.5 {np.mean(sl < 0.5):.3f}; >1.2 {np.mean(sl > 1.2):.3f}")
    print(f"b) pooled slope {b:.3f} [{lo:.3f}, {hi:.3f}]")
    print(f"c) SD observed {obs_sd:.3f}, null mean {null_sd.mean():.3f}, p {p_emp:.4f}")
    print("d) Spearman matrix:")
    print(rho.round(3).to_string())
    print(f"   median off-diagonal {np.nanmedian(off):.3f}; variance share species {shares['species']:.3f}, "
          f"group {shares['group']:.3f}, residual {shares['residual']:.3f}")
    print(f"e) ribosomal n={len(rib)} median {np.median(rib) if len(rib) else float('nan'):.3f} vs others "
          f"{np.median(oth):.3f}, Mann-Whitney p {mw.pvalue if mw is not None else float('nan'):.4g}")
    return {"df": df, "M": M, "x": x, "Y": Y, "P": P, "b": b, "tag": tag}


def main():
    os.makedirs(CACHE, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    margin = pd.read_csv(os.path.join(DATA, "meltome_margin.csv"))
    growth = dict(zip(margin.species, margin.growth_temp_C.astype(float)))
    prot = load_meltome(list(growth))
    accs = sorted(set(prot.ProteinID))
    ann = fetch_uniprot(accs)
    ann = ann[["Entry", "Protein names", "KEGG", "eggNOG"]].drop_duplicates("Entry").rename(
        columns={"Protein names": "pname"})
    prot = prot.merge(ann, left_on="ProteinID", right_on="Entry", how="left")
    prot["kegg_tok"] = prot.KEGG.map(tokens)
    prefixes = {t.split(":")[0] for toks in prot.kegg_tok for t in toks}
    ko_map = fetch_kegg(prefixes)
    prot["kos"] = [sorted({k for t in toks for k in ko_map.get(t, ())}) for toks in prot.kegg_tok]
    prot["eggs"] = prot.eggNOG.map(tokens)
    prot["pname"] = prot.pname.fillna("")

    # Step 1 coverage
    cov = prot.groupby("Organism").agg(
        n=("ProteinID", "size"),
        found=("Entry", lambda s: int(s.notna().sum())),
        ko=("kos", lambda s: int((s.map(len) > 0).sum())),
        egg=("eggs", lambda s: int((s.map(len) > 0).sum())))
    cov["cov_ko"] = cov.ko / cov.n
    cov["cov_egg"] = cov.egg / cov.n
    cov["kept_ko"] = cov.cov_ko >= MIN_COVERAGE
    cov["kept_egg"] = cov.cov_egg >= MIN_COVERAGE
    cov["growth_C"] = cov.index.map(growth)
    cov = cov.sort_values("growth_C")
    print("\nSTEP 1 coverage (30% rule applied per grouping)")
    print(cov.round(3).to_string())
    for sp, r in cov.iterrows():
        rec("coverage", sp, "found", int(r.found))
        rec("coverage", sp, "n_proteins", int(r.n))
        rec("coverage", sp, "n_KO", int(r.ko))
        rec("coverage", sp, "n_eggNOG", int(r.egg))
        rec("coverage", sp, "cov_KO", round(float(r.cov_ko), 4))
        rec("coverage", sp, "cov_eggNOG", round(float(r.cov_egg), 4))
    kept_by = {"KO": [s for s in cov.index if cov.loc[s, "kept_ko"]],
               "eggNOG": [s for s in cov.index if cov.loc[s, "kept_egg"]]}
    for gname, ks in kept_by.items():
        dropped = [s for s in cov.index if s not in ks]
        print(f"{gname}: kept {ks}; dropped {dropped}")
        rec("coverage", gname, "species_dropped", ";".join(dropped) if dropped else "none")

    names_all = {}
    results = {}
    for grouping, col, out_csv in [("KO", "kos", "ortholog_tm.csv"),
                                   ("eggNOG", "eggs", "ortholog_tm_eggnog.csv")]:
        kept = kept_by[grouping]
        prot_k = prot[prot.Organism.isin(kept)].copy()
        agg = build_long(prot_k, col)
        full = filter_groups(agg, kept, growth)
        full["growth_T"] = full.species.map(growth)
        out = full[["group", "species", "growth_T", "Tm", "n_copies", "protein_name"]].copy()
        out["Tm"] = out.Tm.round(3)
        out = out.sort_values(["group", "species"])
        out.to_csv(os.path.join(DATA, out_csv), index=False)
        n_groups = full.group.nunique()
        per_group = full.groupby("group").n_copies.max()
        single_all = full.groupby("group").n_copies.apply(lambda s: bool((s == 1).all()))
        n_single = int(single_all.sum())
        cells_multi = int((full.n_copies > 1).sum())
        n_sp_hist = full.groupby("group").species.nunique().value_counts().sort_index()
        print(f"\nSTEP 2 {grouping}: groups kept {n_groups}; single-copy in every species {n_single}; "
              f"multi-copy cells {cells_multi} of {len(full)}; species-per-group counts {n_sp_hist.to_dict()}")
        print(f"saved data/{out_csv} ({len(out)} rows)")
        rec(grouping, "all", "step2_groups_kept", n_groups)
        rec(grouping, "all", "step2_single_copy_all_species", n_single)
        rec(grouping, "all", "step2_multicopy_cells", cells_multi)
        names = full.groupby("group").protein_name.apply(mode_name).to_dict()
        names_all[grouping] = names
        for setname, spset, minsp in [("all", kept, MIN_SPECIES),
                                      ("bacteria", [s for s in kept if s not in EXCLUDE_BACT], BACT_MIN_SPECIES)]:
            sub = filter_groups(agg, spset, growth, min_sp=minsp)
            if sub.empty:
                print(f"{grouping}/{setname}: no groups pass the rules")
                continue
            M = sub.pivot(index="group", columns="species", values="Tm")[spset]
            results[(grouping, setname)] = analyze(M, growth, grouping, setname, names)
            rec(grouping, setname, "species_set", ";".join(spset))
            rec(grouping, setname, "group_min_species", minsp)

    # Figure: KO grouping, all species
    res = results[("KO", "all")]
    x, Y, P, M = res["x"], res["Y"], res["P"], res["M"]
    slopes = res["df"].slope.values
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1, 1.25]})
    axl.hist(slopes, bins=40, color="0.55", edgecolor="white")
    axl.axvline(0, color="black", ls="--", lw=1, label="slope 0")
    axl.axvline(1, color="firebrick", ls="--", lw=1, label="slope 1 (constant margin)")
    axl.set_xlabel("per-group slope, Tm on growth T (C per C)")
    axl.set_ylabel("ortholog groups (KO)")
    axl.set_title(f"per-group slopes, all species, n={len(slopes)}")
    axl.legend(fontsize=8, loc="upper left")
    gx, gy = [], []
    for g in range(Y.shape[0]):
        m = P[g]
        xs, ys = x[m], Y[g, m]
        o = np.argsort(xs)
        axr.plot(xs[o], ys[o], color="0.6", lw=0.5, alpha=0.2, zorder=1)
        gx.append(xs.mean())
        gy.append(ys.mean())
    gx, gy = np.array(gx), np.array(gy)
    axr.scatter(x[None, :].repeat(Y.shape[0], 0)[P], Y[P], s=5, color="0.35", alpha=0.25, zorder=2)
    b = res["b"]
    a_fit = float(np.mean(gy - b * gx))
    c_ref = float(np.mean(gy - gx))
    xx = np.linspace(x.min() - 3, x.max() + 3, 50)
    axr.plot(xx, a_fit + b * xx, color="black", lw=2, zorder=3, label=f"pooled fit, slope {b:.2f}")
    axr.plot(xx, c_ref + xx, color="firebrick", ls="--", lw=1.5, zorder=3, label="slope 1 reference")
    axr.set_xlabel("growth temperature (C)")
    axr.set_ylabel("Tm (C), median per species")
    axr.set_title("grey: one line per KO group")
    axr.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "ortholog_margin.png"), dpi=150)
    print(f"wrote figures/ortholog_margin.png")

    # Outputs
    summ = pd.DataFrame(SUMMARY, columns=["grouping", "analysis", "metric", "value"])
    summ.to_csv(os.path.join(DATA, "ortholog_summary.csv"), index=False)
    srows = []
    for (grouping, setname), r in results.items():
        d = r["df"].copy()
        d.insert(0, "analysis", setname)
        d.insert(0, "grouping", grouping)
        srows.append(d)
    pd.concat(srows, ignore_index=True).round(4).to_csv(os.path.join(DATA, "ortholog_slopes.csv"), index=False)
    print("\nwrote data/ortholog_summary.csv and data/ortholog_slopes.csv")


if __name__ == "__main__":
    main()
