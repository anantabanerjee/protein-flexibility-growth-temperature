"""Positive control v2 for the SaProt-dG stability predictor. Plan: POSITIVE_CONTROL_STABILITY_v2.md
(committed f243980 before any prediction on these proteins).

Steps (run from research/ unless stated):
  ../.venv/bin/python -I stability_control_v2.py sample     # eligible proteins -> data/stability_control_v2_sample.csv
  ../.venv/bin/python -I stability_control_v2.py fetch      # AlphaFold models (network; needs the PI's permission)
  ../.venv/bin/python -I stability_control_v2.py annotate   # UniProt annotations (network; needs the PI's permission)
  ../.venv/bin/python -I stability_control_v2.py gate       # pLDDT gate and controls -> data/stability_control_v2_gate.csv
  cd external/absolute-stability-predictor && ../venv-stability/bin/python ../../stability_control_v2.py predict
  ../.venv/bin/python -I stability_control_v2.py analyze    # primary and secondary statistics
  ../.venv/bin/python -I stability_control_v2.py selftest   # checks the statistics on synthetic data only

The predict step runs in the predictor's own environment (no pandas there), so it uses the csv module.
Version 1 files (data/stability_control_*.csv without _v2) are never written.
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "stability_control_v2_{}.csv")
SPECIES = ["Oleispira antarctica", "Bacillus subtilis", "Escherichia coli",
           "Geobacillus stearothermophilus", "Picrophilus torridus", "Thermus thermophilus"]
LMIN, LMAX = 60, 150
SEED = 3
N_BOOT = 2000
RIDGE = 1.0
AA = "ACDEFGHIKLMNPQRSTVWY"
WEIGHTS = [f"saprotdg_weights/SaProtdG_weights_augmented_{i}_lora.ckpt" for i in (1, 2, 3)]


# ---------------------------------------------------------------------------- shared helpers
def _pd():
    import numpy as np
    import pandas as pd
    return np, pd


def load_meltome():
    np, pd = _pd()
    files = ["train_promelt_seq.csv", "val_promelt_seq.csv", "test_promelt_seq.csv"]
    m = pd.concat([pd.read_csv(os.path.join(DATA, "meltome", f)) for f in files], ignore_index=True)
    return m[(m.Method == "Meltome/TPP") & m.Organism.isin(SPECIES)]


# ---------------------------------------------------------------------------- step: sample
def step_sample():
    np, pd = _pd()
    m = load_meltome()
    s = m[(m.Length >= LMIN) & (m.Length <= LMAX)].rename(columns={"ProteinID": "acc", "Organism": "species",
                                                                    "cluster#": "cluster"})
    s = s[["acc", "species", "Tm", "Length", "cluster", "sequence"]].sort_values(["species", "acc"])
    assert not s.acc.duplicated().any()
    s.to_csv(OUT.format("sample"), index=False)
    print(s.species.value_counts().to_string(), "\ntotal", len(s))


# ---------------------------------------------------------------------------- step: fetch
def step_fetch():
    np, pd = _pd()
    sys.path.insert(0, HERE)
    import calibrate as C          # installs the tracked get_retry wrapper on pilot
    P = C.P
    s = pd.read_csv(OUT.format("sample"))
    prev = pd.read_csv(OUT.format("fetch")) if os.path.exists(OUT.format("fetch")) else None
    done = {} if prev is None else dict(zip(prev.acc, prev.status))
    rows = []
    for i, r in enumerate(s.itertuples(), 1):
        if done.get(r.acc) in ("cached", "downloaded", "no_model"):
            rows.append(dict(acc=r.acc, species=r.species, status=done[r.acc]))
            continue                                   # failures and retry_exhausted are retried
        cached = os.path.exists(os.path.join(P.AF_DIR, f"{r.acc}.pdb"))
        nf, ne = len(P.FAILED), len(C.RETRY_EXHAUSTED)
        got = P.fetch_model(r.acc)
        if not cached:
            time.sleep(C.PACE_S)
        if got:
            status = "cached" if cached else "downloaded"
        elif len(P.FAILED) > nf:
            status = "download_fail"
        elif len(C.RETRY_EXHAUSTED) > ne:
            status = "retry_exhausted"
        else:
            status = "no_model"
        rows.append(dict(acc=r.acc, species=r.species, status=status))
        if i % 50 == 0:
            pd.DataFrame(rows).to_csv(OUT.format("fetch"), index=False)
            print(i, pd.Series([x["status"] for x in rows]).value_counts().to_dict(), flush=True)
    f = pd.DataFrame(rows)
    f.to_csv(OUT.format("fetch"), index=False)
    print(pd.crosstab(f.species, f.status).to_string())


# ---------------------------------------------------------------------------- step: annotate
def step_annotate():
    np, pd = _pd()
    import requests
    s = pd.read_csv(OUT.format("sample"))
    fields = "accession,protein_name,cc_subunit,go_c,ft_transmem,ft_signal"
    rows = []
    for i in range(0, len(s), 100):
        ids = " OR ".join(f"accession:{a}" for a in s.acc[i:i + 100])
        r = requests.get("https://rest.uniprot.org/uniprotkb/search",
                         params={"query": ids, "fields": fields, "format": "tsv", "size": 500}, timeout=120)
        r.raise_for_status()
        lines = r.text.strip("\n").split("\n")
        head = lines[0].split("\t")
        rows += [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]
        time.sleep(1)
    a = pd.DataFrame(rows).rename(columns={"Entry": "acc"})
    a.to_csv(OUT.format("annot"), index=False)
    print(len(a), "annotated of", len(s))


# ---------------------------------------------------------------------------- step: gate
def step_gate():
    np, pd = _pd()
    sys.path.insert(0, HERE)
    import pilot as P
    s = pd.read_csv(OUT.format("sample"))
    rows = []
    for r in s.itertuples():
        path = os.path.join(P.AF_DIR, f"{r.acc}.pdb")
        if not os.path.exists(path):
            rows.append(dict(acc=r.acc, has_model=False, passes=False))
            continue
        _, pl = P.read_ca(path)
        good = pl >= P.MIN_PLDDT
        rows.append(dict(acc=r.acc, has_model=True, n_model=len(pl), frac_ge70=good.mean(),
                         n_ge70=int(good.sum()), mean_plddt=pl.mean(), frac_lt50=(pl < 50).mean(),
                         passes=bool(good.mean() >= 0.8 and good.sum() >= 50)))
    g = s[["acc", "species"]].merge(pd.DataFrame(rows), on="acc")
    g.to_csv(OUT.format("gate"), index=False)
    print(g.groupby("species")[["has_model", "passes"]].sum().to_string())


# ---------------------------------------------------------------------------- step: predict
def step_predict():
    """Run inside external/absolute-stability-predictor with ../venv-stability/bin/python."""
    import hashlib
    import torch
    sys.path.insert(0, os.getcwd())
    from SaProtdG import SaProtdG, SaProtdG_predict
    torch.set_num_threads(8)
    gate = [r for r in csv.DictReader(open(OUT.format("gate"))) if r["passes"] == "True"]
    out_path = OUT.format("pred")
    done = set()
    if os.path.exists(out_path):
        done = {r["acc"] for r in csv.DictReader(open(out_path))}
    sha = [hashlib.sha256(open(w, "rb").read()).hexdigest() for w in WEIGHTS]
    with open(OUT.format("checkpoints"), "w") as f:
        f.write("checkpoint,sha256\n" + "".join(f"{w},{h}\n" for w, h in zip(WEIGHTS, sha)))
    models = [SaProtdG(w) for w in WEIGHTS]
    new = not os.path.exists(out_path)
    f = open(out_path, "a", newline="")
    w = csv.writer(f)
    if new:
        w.writerow(["acc", "dg_raw", "dg_raw_1", "dg_raw_2", "dg_raw_3", "seq_len"])
    t0 = time.time()
    todo = [r for r in gate if r["acc"] not in done]
    for i, r in enumerate(todo, 1):
        path = os.path.join(DATA, "af", f"{r['acc']}.pdb")
        raw, seq = [], None
        for m in models:
            _, a, seq = SaProtdG_predict(m, path, "A")
            raw.append(float(a[0]))
        w.writerow([r["acc"], sum(raw) / 3] + raw + [len(seq) // 2])
        f.flush()
        if i % 25 == 0:
            print(f"{i}/{len(todo)} {(time.time() - t0) / 60:.1f} min", flush=True)
    f.close()


# ---------------------------------------------------------------------------- statistics
def within_rank(df, col):
    return df.groupby("species")[col].rank(method="average")


def resid(y, Z):
    """NumPy 2.0 with Apple Accelerate raises false floating-point warnings in matmul (checked
    2026-12-04: results finite and equal to a QR solution within 1e-15), so warnings are silenced
    here and finiteness is asserted instead."""
    import numpy as np
    with np.errstate(all="ignore"):
        r = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    assert np.isfinite(r).all()
    return r


def partial_within(df, x, y, controls):
    """Within-species partial Spearman: ranks inside each species, residualise on control ranks
    plus species intercepts over all species, correlate residuals."""
    import numpy as np
    np_, pd = _pd()
    dummies = pd.get_dummies(df.species).astype(float).values
    Z = np.column_stack([dummies] + [within_rank(df, c).values for c in controls])
    ex = resid(within_rank(df, x).values, Z)
    ey = resid(within_rank(df, y).values, Z)
    return float(np.corrcoef(ex, ey)[0, 1])


def partial_global(df, x, y, controls):
    """Secondary: ranks over all species pooled (the form of paper 1's calibration)."""
    import numpy as np
    from scipy import stats
    np_, pd = _pd()
    dummies = pd.get_dummies(df.species).astype(float).values
    Z = np.column_stack([dummies] + [stats.rankdata(df[c]) for c in controls])
    return float(np.corrcoef(resid(stats.rankdata(df[x]), Z), resid(stats.rankdata(df[y]), Z))[0, 1])


def composition_matrix(seqs):
    import numpy as np
    return np.array([[s.count(a) / len(s) for a in AA] for s in seqs])


def composition_prediction(df, seed):
    """Ridge (penalty fixed at RIDGE) of Tm on the 20 amino-acid fractions, standardised within
    species, 5-fold cross-validation inside each species; out-of-fold prediction per protein."""
    import numpy as np
    pred = np.full(len(df), np.nan)
    rng = np.random.default_rng(seed)
    for sp, idx in df.groupby("species").indices.items():
        X = composition_matrix(df.sequence.values[idx])
        X = (X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1)
        y = df.Tm.values[idx]
        folds = rng.permutation(len(idx)) % 5
        for k in range(5):
            tr, te = folds != k, folds == k
            Xt = np.column_stack([np.ones(tr.sum()), X[tr]])
            pen = RIDGE * np.eye(Xt.shape[1])
            pen[0, 0] = 0
            with np.errstate(all="ignore"):          # false Accelerate warnings, see resid()
                b = np.linalg.solve(Xt.T @ Xt + pen, Xt.T @ y[tr])
                pred[idx[te]] = np.column_stack([np.ones(te.sum()), X[te]]) @ b
    assert np.isfinite(pred).all()
    return pred


CTRL_A = ["Length", "mean_plddt", "frac_lt50"]


def stats_AB(df, seed):
    d = df.copy()
    d["comp_pred"] = composition_prediction(d, seed)
    a = partial_within(d, "dg_raw", "Tm", CTRL_A)
    b = partial_within(d, "dg_raw", "Tm", CTRL_A + ["comp_pred"])
    return a, b


def bootstrap(df, fn, seed=SEED, n=N_BOOT):
    """Resample proteins within each species; fn(df_resampled, draw_index) -> tuple of statistics."""
    import numpy as np
    rng = np.random.default_rng(seed)
    groups = list(df.groupby("species").indices.values())
    out = []
    for b in range(n):
        idx = np.concatenate([rng.choice(g, size=len(g), replace=True) for g in groups])
        out.append(fn(df.iloc[idx].reset_index(drop=True), b))
    return np.array(out)


def decide(n_scored, eligible_species, a_lo, a_hi, b_lo, positive_species):
    if n_scored < 300 or eligible_species < 3:
        return "UNINFORMATIVE"
    if a_lo > 0.10 and b_lo > 0 and positive_species >= 3:
        return "PASS"
    if a_hi < 0.10:
        return "FAIL"
    return "INCONCLUSIVE"


# ---------------------------------------------------------------------------- step: analyze
def step_analyze():
    np, pd = _pd()
    s = pd.read_csv(OUT.format("sample"))
    g = pd.read_csv(OUT.format("gate"))
    p = pd.read_csv(OUT.format("pred"))
    d = s.merge(g[g.passes].drop(columns="species"), on="acc").merge(p, on="acc")
    counts = d.species.value_counts()
    elig = counts[counts >= 50].index.tolist()
    rows = []

    def add(section, scope, est, lo=np.nan, hi=np.nan, n=np.nan, note=""):
        rows.append(dict(section=section, scope=scope, est=est, lo=lo, hi=hi, n=n, note=note))

    a, b = stats_AB(d, SEED)
    boot = bootstrap(d, lambda x, i: stats_AB(x, SEED + 1 + i))
    a_lo, a_hi = np.percentile(boot[:, 0], [2.5, 97.5])
    b_lo, b_hi = np.percentile(boot[:, 1], [2.5, 97.5])
    per = {}
    for sp in elig:
        x = d[d.species == sp].reset_index(drop=True)
        per[sp] = partial_within(x, "dg_raw", "Tm", CTRL_A)
    pos = sum(v > 0 for v in per.values())
    verdict = decide(len(d), len(elig), a_lo, a_hi, b_lo, pos)
    add("primary", "A: controls length, pLDDT, frac<50", a, a_lo, a_hi, len(d))
    add("primary", "B: A + composition prediction", b, b_lo, b_hi, len(d))
    add("primary", "eligible species with positive A", pos, n=len(elig))
    add("primary", "VERDICT " + verdict, np.nan, n=len(d))
    for sp, v in per.items():
        x = d[d.species == sp].reset_index(drop=True)
        bt = bootstrap(x, lambda y, i: (partial_within(y, "dg_raw", "Tm", CTRL_A),), n=1000)[:, 0]
        add("s1_per_species", sp, v, *np.percentile(bt, [2.5, 97.5]), n=len(x))
    add("s2_global_ranks", "A, ranks over all species", partial_global(d, "dg_raw", "Tm", CTRL_A), n=len(d))
    d["ivywrel"] = [sum(s_.count(c) for c in "IVYWREL") / len(s_) for s_ in d.sequence]
    d["charged"] = [sum(s_.count(c) for c in "DEKR") / len(s_) for s_ in d.sequence]
    d["comp_pred"] = composition_prediction(d, SEED)
    for c in ("ivywrel", "charged", "comp_pred"):
        add("s3_composition", c, partial_within(d, c, "Tm", CTRL_A), n=len(d))
    if os.path.exists(OUT.format("annot")):
        an = pd.read_csv(OUT.format("annot")).fillna("")
        an.columns = [c.strip() for c in an.columns]
        name = an.filter(like="Protein names").iloc[:, 0].str.lower()
        sub = an.filter(like="Subunit").iloc[:, 0].str.lower() + " " + an.filter(like="Gene Ontology").iloc[:, 0].str.lower()
        mem = (an.filter(like="Transmembrane").iloc[:, 0] != "") | (an.filter(like="Signal").iloc[:, 0] != "")
        flags = pd.DataFrame({"acc": an.acc, "ribosomal": name.str.contains("ribosomal protein"),
                              "complex": sub.str.contains("complex"), "membrane": mem})
        d2 = d.merge(flags, on="acc", how="left").fillna({"ribosomal": False, "complex": False, "membrane": False})
        for f in ("ribosomal", "complex", "membrane"):
            x = d2[~d2[f].astype(bool)].reset_index(drop=True)
            add("s4_without", f, partial_within(x, "dg_raw", "Tm", CTRL_A), n=len(x),
                note=f"flagged mean dg {d2[d2[f].astype(bool)].dg_raw.mean():.3f} vs unflagged {x.dg_raw.mean():.3f}")
    else:
        add("s4_without", "annotations missing", np.nan)
    for sp, x in d.groupby("species"):
        q = x.Tm.rank(pct=True)
        add("s5_edges", sp, np.nan, n=len(x), note=f"tied Tm {int(x.Tm.duplicated(keep=False).sum())}; "
            f"top2% {int((q > 0.98).sum())}; bottom2% {int((q <= 0.02).sum())}; "
            f"dg at output limits {int(((x.dg_raw - d.dg_raw.min()).abs() < 0.01).sum() + ((x.dg_raw - d.dg_raw.max()).abs() < 0.01).sum())}")
    q = d.groupby("species").Tm.rank(pct=True)
    x = d[(q > 0.05) & (q <= 0.95)].reset_index(drop=True)
    add("s5_edges", "A without top and bottom 5% Tm", partial_within(x, "dg_raw", "Tm", CTRL_A), n=len(x))
    x = d[d.frac_ge70 >= 0.9].reset_index(drop=True)
    add("s6_disorder", "A, models with >=90% residues pLDDT>=70", partial_within(x, "dg_raw", "Tm", CTRL_A), n=len(x))
    for sp in d.species.unique():
        x = d[d.species != sp].reset_index(drop=True)
        add("s7_leave_one_out", sp, partial_within(x, "dg_raw", "Tm", CTRL_A), n=len(x))
    dm = pd.get_dummies(d.species).astype(float).values
    Z = np.column_stack([dm, d.Tm.values])
    add("s8_compression", "kcal/mol per C (species intercepts)", float(np.linalg.lstsq(Z, d.dg_raw.values, rcond=None)[0][-1]))
    add("s8_compression", "Spearman dg with mean pLDDT, within species", partial_within(d, "dg_raw", "mean_plddt", ["Length"]))
    gt = pd.read_csv(os.path.join(DATA, "meltome_species.csv"))
    gt = gt[gt.condition == "Meltome/TPP"].set_index("species").growth_temp_C.to_dict()
    d["growth_t"] = d.species.map(gt).astype(float)
    pairs = []
    for cl, x in d.groupby("cluster"):
        x = x.reset_index(drop=True)
        for i in range(len(x)):
            for j in range(i + 1, len(x)):
                lo_, hi_ = (x.iloc[i], x.iloc[j]) if x.growth_t[i] < x.growth_t[j] else (x.iloc[j], x.iloc[i])
                if hi_.growth_t - lo_.growth_t >= 10:
                    pairs.append(dict(cluster=cl, pred=hi_.dg_raw > lo_.dg_raw, comp=hi_.ivywrel > lo_.ivywrel))
    pr = pd.DataFrame(pairs)
    ncl = pr.cluster.nunique() if len(pr) else 0
    if ncl >= 20:
        cls = pr.groupby("cluster")
        rng = np.random.default_rng(SEED)
        keys = list(cls.groups)
        bt = []
        for _ in range(N_BOOT):
            pick = pd.concat([cls.get_group(k) for k in rng.choice(keys, len(keys))])
            bt.append((pick.pred.mean(), pick.comp.mean()))
        bt = np.array(bt)
        add("s9_between_species", "predictor: hotter member higher", pr.pred.mean(), *np.percentile(bt[:, 0], [2.5, 97.5]), n=len(pr), note=f"{ncl} clusters")
        add("s9_between_species", "IVYWREL: hotter member higher", pr.comp.mean(), *np.percentile(bt[:, 1], [2.5, 97.5]), n=len(pr), note=f"{ncl} clusters")
    else:
        add("s9_between_species", "UNINFORMATIVE (fewer than 20 clusters)", np.nan, n=len(pr), note=f"{ncl} clusters")
    out = pd.DataFrame(rows)
    out.to_csv(OUT.format("summary"), index=False, float_format="%.4f")
    print(out.to_string())


# ---------------------------------------------------------------------------- step: selftest
def step_selftest():
    """Synthetic data only: the statistic recovers a planted within-species correlation, ignores
    species offsets, and the decision rule maps bounds to the planned outcomes."""
    np, pd = _pd()
    rng = np.random.default_rng(0)
    rows = []
    for k, sp in enumerate(["s1", "s2", "s3", "s4"]):
        n = 200
        L = rng.integers(60, 150, n)
        u = rng.normal(size=n)
        tm = 40 + 15 * k + 5 * u                                  # big species offsets in Tm
        dg = 2 + 3 * k + 0.3 * u + rng.normal(size=n) * 0.95       # and in the predictor
        seq = ["".join(rng.choice(list(AA), size=int(l))) for l in L]
        rows += [dict(species=sp, Tm=tm[i], dg_raw=dg[i], Length=L[i], mean_plddt=rng.uniform(70, 95),
                      frac_lt50=rng.uniform(0, 0.1), sequence=seq[i]) for i in range(n)]
    d = pd.DataFrame(rows)
    a, b = stats_AB(d, SEED)
    assert 0.2 < a < 0.4, a                      # planted correlation about 0.3
    assert abs(a - b) < 0.05, (a, b)             # random sequences: composition adds nothing
    d0 = d.copy()
    d0["dg_raw"] = d0.groupby("species").dg_raw.transform(lambda v: rng.permutation(v.values))
    a0, _ = stats_AB(d0, SEED)
    assert abs(a0) < 0.1, a0                      # species offsets alone give nothing
    assert decide(299, 4, .2, .4, .1, 4) == "UNINFORMATIVE"
    assert decide(800, 2, .2, .4, .1, 2) == "UNINFORMATIVE"
    assert decide(800, 4, .11, .3, .01, 3) == "PASS"
    assert decide(800, 4, .11, .3, -.01, 3) == "INCONCLUSIVE"
    assert decide(800, 4, .11, .3, .01, 2) == "INCONCLUSIVE"
    assert decide(800, 4, -.1, .09, -.2, 1) == "FAIL"
    bt = bootstrap(d, lambda x, i: (partial_within(x, "dg_raw", "Tm", CTRL_A),), n=200)
    lo, hi = np.percentile(bt[:, 0], [2.5, 97.5])
    assert lo < a < hi and hi - lo < 0.2, (lo, hi)
    print(f"selftest passed: planted A {a:.3f} [{lo:.3f}, {hi:.3f}], B {b:.3f}, shuffled {a0:.3f}")


if __name__ == "__main__":
    {"sample": step_sample, "fetch": step_fetch, "annotate": step_annotate, "gate": step_gate,
     "predict": step_predict, "analyze": step_analyze, "selftest": step_selftest}[sys.argv[1]]()
