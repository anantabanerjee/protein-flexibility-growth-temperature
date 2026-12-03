"""Does counting histidine as a base drive the salt-bridge / growth-temperature result?

Usage (run from this file, never pasted into a shell: it starts worker processes):
  ../.venv/bin/python salt_bridge_his.py

What it does: for every protein in confirm_exploratory_signatures.csv and
  confirm_confirmatory_signatures.csv it recomputes salt bridges per 100 kept residues by
  the identical procedure as signatures.structure_features (pLDDT >= 70 residues only,
  4.0 A cutoff, each residue pair counted once, n = kept residues), twice:
  (a) bases = Lys NZ, Arg NE/NH1/NH2, His ND1/NE2 (the stored definition; asserted to
      reproduce the stored salt_bridges_per100 to < 1e-6), (b) the same without His.
  Both columns are then fitted exactly as secondary.sasa() fits a new signature (z-score
  within family, CF.sig_fit at each of SG.LEVELS, own_bootstrap, CF.pooled).
  features.py is not edited; BASE_ATOMS is swapped inside the worker process only.
Outputs: data/salt_bridge_his_proteins.csv (acc, sb_with_his, sb_no_his),
         data/salt_bridge_his.csv (pooled rows, one per set x level x variant).

Why: a reviewer asked whether His as a base drives the rise of salt bridges with growth
  temperature. This is a post hoc robustness check, not part of the preregistered tests.

How it can fail: the with-His column not matching stored values (changed parsing or QC)
  stops the script on the assertion; proteins failing QC in signatures.py have NaN stored
  values and are excluded from the check; the pooled with-His rows should match
  confirm_*_secondary.csv (compare by eye, printed); His is only one of several
  charge-assignment simplifications (no pH or protonation model), so a null here does not
  mean the metric is chemically exact.
"""
import os
import sys
import time
import warnings
from multiprocessing import Pool

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import confirm as CF  # noqa: E402
import features as F  # noqa: E402
import secondary as SEC  # noqa: E402
import signatures as SG  # noqa: E402

DATA = os.path.join(HERE, "data")
WORKERS = 8
NO_HIS = {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2")}
WITH_HIS = set(F.BASE_ATOMS)


def _sb(acc):
    atoms = F.read_structure(os.path.join(DATA, "af", f"{acc}.pdb"))
    is_ca = atoms["name"] == "CA"
    keep_res = atoms["plddt"][is_ca] >= SG.MIN_PLDDT
    kept = atoms["resnum"][is_ca][keep_res]
    mask = np.isin(atoms["resnum"], kept)
    a = {k: v[mask] for k, v in atoms.items()}
    n = int((a["name"] == "CA").sum())
    out = []
    for bases in (WITH_HIS, NO_HIS):
        F.BASE_ATOMS = bases                     # worker-local swap; features.py untouched
        out.append(100.0 * F.salt_bridges(a)[0] / n if n else np.nan)
    F.BASE_ATOMS = WITH_HIS
    return acc, out[0], out[1]


def main():
    t0 = time.time()
    tabs = {k: pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv")) for k in ("exploratory", "confirmatory")}
    accs = sorted(set(tabs["exploratory"].acc) | set(tabs["confirmatory"].acc))
    with Pool(WORKERS) as pool:
        res = pool.map(_sb, accs, chunksize=25)
    prot = pd.DataFrame(res, columns=["acc", "sb_with_his", "sb_no_his"])
    prot.to_csv(os.path.join(DATA, "salt_bridge_his_proteins.csv"), index=False, float_format="%.10g")
    p = prot.set_index("acc")

    stored = pd.concat(tabs.values()).drop_duplicates("acc").set_index("acc").salt_bridges_per100
    d = (p.sb_with_his.reindex(stored.index) - stored).abs()
    print(f"proteins {len(accs)}, stored values {stored.notna().sum()}, NaN computed {p.sb_with_his.isna().sum()}")
    print(f"max abs difference with-His vs stored: {np.nanmax(d):.3e}")
    assert np.nanmax(d) < 1e-6 and d.isna().sum() == 0, "reproduction failed"
    ok = p.dropna()
    ok = ok[ok.sb_with_his > 0]
    rel = 1 - ok.sb_no_his / ok.sb_with_his
    print(f"median relative drop when His excluded: {rel.median():.3f}  (n={len(ok)})")
    print(f"Pearson r with vs no His: {np.corrcoef(p.dropna().sb_with_his, p.dropna().sb_no_his)[0][1]:.4f}")

    rows = []
    for variant, col in (("with_his", "sb_with_his"), ("no_his", "sb_no_his")):
        for setname, table in tabs.items():
            table = table.assign(**{"sb": table.acc.map(p[col])})
            fits = {lv: [] for lv in SG.LEVELS}
            genes = CF.EXPLORATORY if setname == "exploratory" else SEC.CONF
            for g in genes:
                if CF.flex_fit(g) is None:
                    continue
                pil, _ = A.load(g, DATA)
                ref_n = pil[pil.domain == "Bacteria"].n.median()
                fam = SEC.zscore(table[table.gene == g].reset_index(drop=True).copy(), ["sb"])
                for lv in SG.LEVELS:
                    ft = CF.sig_fit(fam, "sb", lv, ref_n)
                    ft.own_bootstrap()
                    fits[lv].append(ft)
            for lv in SG.LEVELS:
                q = CF.pooled(fits[lv])
                t = q["mu"] / q["se_hk"]
                rows.append(dict(variant=variant, set=setname, level=lv, k=q["k"], est=q["mu"],
                                 lo95=q["lo_hk"], hi95=q["hi_hk"], I2=q["I2"],
                                 p=2 * stats.t.sf(abs(t), q["k"] - 1)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "salt_bridge_his.csv"), index=False, float_format="%.5g")
    print(out.round(4).to_string(index=False))
    for k in ("confirmatory", "exploratory"):
        s = pd.read_csv(os.path.join(DATA, f"confirm_{k}_secondary.csv"))
        s = s[(s.quantity == "salt_bridges_per100") & s.note.isna()]
        print(k, "stored:", s[["level", "k", "est", "lo_hk", "hi_hk"]].round(4).values.tolist())
    print(f"runtime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
