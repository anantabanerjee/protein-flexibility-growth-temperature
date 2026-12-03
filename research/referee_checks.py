"""Checks added after an internal mock referee report on draft v0.8 (all post hoc).

Usage:  ../.venv/bin/python referee_checks.py

1. Sample counts and the overlap of species between the exploratory and confirmatory sets.
2. How many separate clades hold the hot species (growth temperature >= 50 C).
3. Salt bridges under the tree model with GC, adding charged fraction as a covariate:
   do hot proteins have more salt bridges than their charged composition predicts?
4. AlphaFold confidence against temperature under the same tree model: mean pLDDT over
   all residues, and the fraction of residues kept after the pLDDT >= 70 filter.

Tree model: tree.pgls (Pagel's lambda on a grid, GTDB tree), one fit per family, pooled
by pooled.pool (DerSimonian-Laird mean, Hartung-Knapp interval). The intervals treat
families as independent, so they are too narrow (see tree_cluster.py).
How it can fail: a covariate measured with noise under-corrects, so check 3 can leave a
salt-bridge slope that is still partly composition.

Outputs: data/referee_counts.csv, data/referee_tree.csv
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import pooled as PL  # noqa: E402
import short as S  # noqa: E402
import tree as T  # noqa: E402

DATA = os.path.join(HERE, "data")
HOT = 50.0


def z(v):
    v = np.asarray(v, float)
    out = np.full(len(v), np.nan)
    fin = np.isfinite(v)
    out[fin] = (v[fin] - v[fin].mean()) / v[fin].std(ddof=1)
    return out


def counts(tabs, used, smap):
    rows = []
    e, c = tabs["exploratory"], tabs["confirmatory"]
    c = c[c.gene.isin(used["confirmatory"])]
    for name, t in (("exploratory", e), ("confirmatory", c)):
        rows += [(name, "families", t.gene.nunique()), (name, "proteins", len(t)),
                 (name, "bacterial proteins", int((t.domain == "Bacteria").sum())),
                 (name, "species", t.taxid.nunique())]
        b = t[t.domain == "Bacteria"].drop_duplicates("taxid").merge(
            smap[["taxid", "tip", "gtdb_phylum", "gtdb_family"]], on="taxid", how="left")
        hot = b[b.ogt >= HOT]
        rows += [(name, "bacterial species", len(b)), (name, "bacterial species mapped to tree", int(b.tip.notna().sum())),
                 (name, "tree tips", b.tip.nunique()),
                 (name, "hot bacterial species", len(hot)),
                 (name, "GTDB phyla with a hot species", hot.gtdb_phylum.nunique()),
                 (name, "GTDB families with a hot species", hot.gtdb_family.nunique()),
                 (name, "GTDB families with hot and non-hot species",
                  len(set(hot.gtdb_family.dropna()) & set(b[b.ogt < HOT].gtdb_family.dropna()))),
                 (name, "hot species in the largest hot GTDB family",
                  int(hot.gtdb_family.value_counts().iloc[0]) if len(hot) else 0)]
    se, sc = set(e.taxid), set(c.taxid)
    new = c[~c.taxid.isin(se)].drop_duplicates("taxid")
    rows += [("both", "species in both sets", len(se & sc)),
             ("confirmatory", "species not in the exploratory set", len(sc - se)),
             ("confirmatory", "hot species not in the exploratory set", int((new.ogt >= HOT).sum())),
             ("both", "proteins in both sets", len(set(e.acc) & set(c.acc)))]
    out = pd.DataFrame(rows, columns=["set", "quantity", "value"])
    out.to_csv(os.path.join(DATA, "referee_counts.csv"), index=False)
    print(out.to_string(index=False))


def main():
    smap = pd.read_csv(os.path.join(DATA, "gtdb_species_map.csv"))
    tabs = {k: pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv")) for k in T.SETS}
    tf = pd.read_csv(os.path.join(DATA, "tree_families.csv"))
    used = {k: sorted(set(tf[tf.set == k].gene)) for k in T.SETS}
    counts(tabs, used, smap)

    need = set()
    for k in T.SETS:
        t = pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv"))
        need |= set(smap[smap.taxid.isin(t[t.domain == "Bacteria"].taxid)].tip)
    labels, C = T.shared_path_matrix(need)
    pos = {lab: i for i, lab in enumerate(labels)}
    # name -> (response column, extra covariate columns)
    models = {"salt_bridges_per100": ("salt_bridges_per100", []),
              "salt_bridges_per100 | charged fraction": ("salt_bridges_per100", ["frac_charged"]),
              "mean_plddt_all_residues": ("plddt_all", []),
              "fraction_residues_kept": ("kept", [])}
    rows = []
    for setname in T.SETS:
        for g in used[setname]:
            pil, _ = A.load(g, DATA)
            ref_n = pil[pil.domain == "Bacteria"].n.median()
            for c in ("plddt_all", "length_full"):   # older pilot tables lack these columns
                if c not in pil:
                    pil[c] = np.nan
            fam = tabs[setname][tabs[setname].gene == g].merge(
                pil[["acc", "plddt_all", "length_full"]], on="acc", how="left")
            fam = fam.assign(kept=fam.n / fam.length_full)
            cols = sorted({c for y, ex in models.values() for c in [y] + ex})
            for c in cols:
                fam["z_" + c] = z(fam[c].values)
            fam = fam[(fam.domain == "Bacteria") & ((fam.n - ref_n).abs() / ref_n <= S.LEN_TOL)]
            fam = fam.assign(x=fam.ogt / 10.0, lnN=np.log(fam.n))
            fam = fam.merge(smap[["taxid", "tip", "gc"]], on="taxid", how="inner")
            df = fam.groupby("tip")[["z_" + c for c in cols] + ["x", "lnN", "gc"]].mean().reset_index()
            df = df[df.tip.isin(pos)].reset_index(drop=True)
            for name, (y, extra) in models.items():
                need = ["z_" + y, "gc"] + ["z_" + c for c in extra]
                d = df[np.isfinite(df[need]).all(axis=1)].reset_index(drop=True)
                if len(d) < T.MIN_TIPS or not d["z_" + y].std() > 0:
                    continue
                ii = [pos[t] for t in d.tip]
                Cq = T.to_correlation(C[np.ix_(ii, ii)])
                X = np.column_stack([np.ones(len(d)), d.x, d.lnN, d.gc] + [d["z_" + c] for c in extra])
                est, se, lam = T.pgls(d["z_" + y].values, X, Cq)
                rows.append(dict(set=setname, gene=g, model=name, n_tips=len(d), est=est, se=se, lam=lam))
    fam = pd.DataFrame(rows)
    out = []
    for setname in ("confirmatory", "all"):
        sub = fam if setname == "all" else fam[fam.set == setname]
        for name, d in sub.groupby("model", sort=False):
            d = d[np.isfinite(d.est) & np.isfinite(d.se) & (d.se > 0)]
            p = PL.pool(d.est.values, d.se.values)
            out.append(dict(set=setname, model=name, k=p["k"], est=p["mu"], lo95=p["lo_hk"], hi95=p["hi_hk"],
                            I2=p["I2"], median_lambda=d.lam.median()))
    out = pd.DataFrame(out)
    out.to_csv(os.path.join(DATA, "referee_tree.csv"), index=False, float_format="%.5g")
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
