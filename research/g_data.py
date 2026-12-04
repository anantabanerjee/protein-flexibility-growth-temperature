"""Project 2 (option G) data steps. Plan: PLAN_G.md (version 2).

Usage:
  ../.venv/bin/python g_data.py split      # exclusions 1-4, phylum-stratified order split -> data/G_split.csv
  ../.venv/bin/python g_data.py download   # NCBI Datasets protein FASTA, one request at a time (needs PI approval)
  ../.venv/bin/python g_data.py status     # counts per download status
  ../.venv/bin/python g_data.py signatures # proteome QC (exclusion 5) and signatures -> data/G_counts.csv, data/G_signatures.csv

Signatures step added 2026-12-04 after PLAN_G.md v2 and G_split.csv were committed (66df3e9).
"""
import io
import json
import os
import sys
import time
import zipfile
import hashlib

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
PROT = os.path.join(D, "proteomes")
LAB_DEFAULTS = [25, 28, 30, 37]
SEED0 = 20261204
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download?include_annotation_type=PROT_FASTA"


def log(msg):
    print(msg, flush=True)


def tips_after_exclusions():
    t = pd.read_csv(os.path.join(D, "temperature_data.tsv"), sep="\t")
    t = t[t.domain == "Bacteria"]
    n0 = t.taxid.nunique()
    t = t[~t.temperature.isin(LAB_DEFAULTS)]                       # exclusion 1, entry level
    log(f"excl 1 (lab defaults, entry level): taxids {n0} -> {t.taxid.nunique()}")
    m = pd.read_csv(os.path.join(D, "gtdb_species_map.csv"))
    m = m[m.taxid.isin(t.taxid)]
    n1 = len(m)
    m = m[m.tip_share >= 0.5]                                      # exclusion 2
    log(f"excl 2 (tip_share < 0.5): mapped taxids {n1} -> {len(m)}")
    e = t.merge(m[["taxid", "tip"]], on="taxid")
    g = e.groupby("tip").temperature.agg(ogt="mean", lo="min", hi="max", n_entries="size")
    n2 = len(g)
    g = g[(g.hi - g.lo) <= 10]                                     # exclusion 3
    log(f"excl 3 (entries on a tip span > 10 C): tips {n2} -> {len(g)}")
    cols = ["accession", "checkm_completeness", "checkm_contamination", "gc_percentage",
            "protein_count", "gtdb_taxonomy"]
    md = pd.read_csv(os.path.join(D, "gtdb", "bac120_metadata.tsv.gz"), sep="\t",
                     usecols=lambda c: c in cols, low_memory=False).set_index("accession")
    md = md.loc[md.index.intersection(g.index)]
    ok = md[(md.checkm_completeness >= 90) & (md.checkm_contamination <= 5)]   # exclusion 4
    log(f"excl 4 (CheckM): tips {len(md)} -> {len(ok)}")
    g = g.loc[ok.index].join(ok)
    tax = g.gtdb_taxonomy.str.split(";")
    g["phylum"], g["order"], g["family"] = tax.str[1], tax.str[3], tax.str[4]
    return g


def assign(g, seed):
    rng = np.random.default_rng(seed)
    expl = set()
    for ph in sorted(g.phylum.unique()):
        orders = np.array(sorted(g[g.phylum == ph].order.unique()))
        if len(orders) < 2:
            continue
        k = int(round(0.25 * len(orders)))
        expl |= set(rng.choice(orders, size=k, replace=False)) if k else set()
    return np.where(g.order.isin(expl), "exploratory", "confirmatory")


def split():
    g = tips_after_exclusions()
    seed, failed = SEED0, []
    while True:
        s = assign(g, seed)
        c = g[s == "confirmatory"]
        ok = (c.ogt >= 50).sum() >= 150 and (c.ogt < 20).sum() >= 40 and len(c) >= 0.6 * len(g)
        if ok:
            break
        failed.append(seed)
        seed += 1
    g["set"] = s
    out = g.reset_index().rename(columns={"index": "tip"})
    out["assembly"] = out.tip.str[3:]
    out = out[["tip", "assembly", "set", "ogt", "n_entries", "gc_percentage", "protein_count",
               "checkm_completeness", "checkm_contamination", "phylum", "order", "family"]]
    out.to_csv(os.path.join(D, "G_split.csv"), index=False, float_format="%.6g")
    log(f"seed used {seed}; failed seeds {failed}")
    for k, x in out.groupby("set"):
        log(f"{k}: tips {len(x)}, orders {x.order.nunique()}, phyla {x.phylum.nunique()}, "
            f">=50C {(x.ogt >= 50).sum()}, >=60C {(x.ogt >= 60).sum()}, <20C {(x.ogt < 20).sum()}")
    est = out.protein_count.sum() * 1.02e6 / 4810 / 1e9
    log(f"download estimate (calibrated on GCF_000010525.1): {est:.2f} GB for {len(out)} genomes")


def _fetch(acc):
    import requests
    r = requests.get(API.format(acc), timeout=120)
    if r.status_code == 404:
        return "not_found", None
    r.raise_for_status()
    z = zipfile.ZipFile(io.BytesIO(r.content))
    faa = [n for n in z.namelist() if n.endswith("protein.faa")]
    if not faa:
        return "no_annotation", None
    data = z.read(faa[0])
    md5 = {}
    if "md5sum.txt" in z.namelist():
        for line in z.read("md5sum.txt").decode().splitlines():
            h, _, name = line.partition("  ")
            md5[name.strip()] = h.strip()
    want = md5.get(faa[0])
    if want and hashlib.md5(data).hexdigest() != want:
        return "md5_mismatch", None
    return "ok", data, len(r.content)


def download(limit=None):
    import gzip
    os.makedirs(PROT, exist_ok=True)
    sp = pd.read_csv(os.path.join(D, "G_split.csv"))
    stat_path = os.path.join(D, "G_download_status.csv")
    done = pd.read_csv(stat_path) if os.path.exists(stat_path) else pd.DataFrame(columns=["assembly", "status", "bytes"])
    have = set(done[done.status.isin(["ok", "not_found", "no_annotation"])].assembly)
    todo = [a for a in sp.assembly if a not in have][: limit]
    rows = done[done.assembly.isin(have)].to_dict("records")
    total = done[done.status == "ok"].bytes.sum() if len(done) else 0
    for i, acc in enumerate(todo):
        status, nbytes = "download_fail", 0
        for attempt in range(3):
            try:
                res = _fetch(acc)
                status = res[0]
                if status == "ok":
                    with gzip.open(os.path.join(PROT, acc + ".faa.gz"), "wb") as fh:
                        fh.write(res[1])
                    nbytes = res[2]
                break
            except Exception as exc:  # noqa: BLE001
                status = "download_fail:" + type(exc).__name__
                time.sleep(5 * (attempt + 1))
        rows.append(dict(assembly=acc, status=status, bytes=nbytes))
        total += nbytes
        if (i + 1) % 50 == 0 or i + 1 == len(todo):
            pd.DataFrame(rows).to_csv(stat_path, index=False)
            log(f"{i + 1}/{len(todo)} this run; transferred so far {total / 1e9:.2f} GB")
        time.sleep(0.35)          # polite: about 3 requests per second at most (NCBI limit without key)
    pd.DataFrame(rows).to_csv(stat_path, index=False)


AA = "ACDEFGHIKLMNPQRSTVWY"
AMBIG = set("XBZJ")


def parse_counts(path):
    """Content rules of PLAN_G 3. Returns pooled counts (all kept proteins and those >= 100 aa),
    per-protein count rows (for per-protein medians) and QC numbers."""
    import gzip
    idx = {a: i for i, a in enumerate(AA)}
    pooled, pooled100 = np.zeros(20, np.int64), np.zeros(20, np.int64)
    per = []
    n_rec = n_stop = n_short = 0
    amb = tot = 0
    seq = []

    def flush():
        nonlocal n_rec, n_stop, n_short, amb, tot
        if not seq:
            return
        q = "".join(seq).upper()
        n_rec += 1
        if q.endswith("*"):
            q = q[:-1]
        if "*" in q:
            n_stop += 1
            return
        amb += sum(q.count(c) for c in AMBIG)
        tot += len(q)
        c = np.zeros(20, np.int64)
        for a, k in zip(*np.unique(np.frombuffer(q.encode(), "S1"), return_counts=True)):
            j = idx.get(a.decode())
            if j is not None:
                c[j] += k
        if c.sum() < 50:
            n_short += 1
            return
        pooled[:] += c
        if c.sum() >= 100:
            pooled100[:] += c
        per.append(c)

    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                seq = []
            else:
                seq.append(line.strip())
        flush()
    return pooled, pooled100, np.array(per), dict(n_records=n_rec, n_internal_stop=n_stop, n_short=n_short,
                                                  frac_ambig=amb / max(tot, 1))


def sigs_from_counts(c):
    """The five signatures of PLAN_G 4 from a 20-vector (or rows of them), with their transforms."""
    c = np.atleast_2d(c).astype(float)
    f = {a: c[:, i] for i, a in enumerate(AA)}
    n = c.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ivy = sum(f[a] for a in "IVYWREL") / n
        chg = (f["D"] + f["E"] + f["K"] + f["R"]) / n
        cvp = chg - (f["N"] + f["Q"] + f["S"] + f["T"]) / n
        ekqh = np.log((f["E"] + f["K"]) / (f["Q"] + f["H"]))
        rr = f["R"] / (f["R"] + f["K"])
        rlogit = np.log(rr / (1 - rr))
    return dict(ivywrel=ivy, cvp=cvp, log_ekqh=ekqh, logit_rratio=rlogit, charged=chg)


def signatures():
    sp = pd.read_csv(os.path.join(D, "G_split.csv"))
    st = pd.read_csv(os.path.join(D, "G_download_status.csv"))
    ok = set(st[st.status == "ok"].assembly)
    rows, crow = [], []
    for k, acc in enumerate(sp.assembly):
        path = os.path.join(PROT, acc + ".faa.gz")
        if acc not in ok or not os.path.exists(path):
            continue
        pooled, p100, per, qc = parse_counts(path)
        n_kept = len(per)
        excl = []
        if n_kept < 1000:
            excl.append("lt1000_proteins")
        if qc["frac_ambig"] > 0.01:
            excl.append("ambig_gt1pct")
        if qc["n_internal_stop"] > 0.01 * max(qc["n_records"], 1):
            excl.append("internal_stop_gt1pct")
        r = dict(assembly=acc, n_kept=n_kept, excluded=";".join(excl), **qc)
        for name, v in sigs_from_counts(pooled).items():
            r[name] = v[0]
        for name, v in sigs_from_counts(p100).items():
            r[name + "_ge100"] = v[0]
        if n_kept:
            pp = sigs_from_counts(per)
            for name, v in pp.items():
                r[name + "_ppmed"] = float(np.nanmedian(v[np.isfinite(v)])) if np.isfinite(v).any() else np.nan
        rows.append(r)
        crow.append(dict(assembly=acc, **{a: int(pooled[i]) for i, a in enumerate(AA)}))
        if (k + 1) % 500 == 0:
            log(f"{k + 1} genomes scanned")
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(D, "G_signatures.csv"), index=False, float_format="%.8g")
    pd.DataFrame(crow).to_csv(os.path.join(D, "G_counts.csv"), index=False)
    n_ex = (out.excluded != "").sum()
    log(f"genomes with signatures: {len(out)}; excluded by rule 5: {n_ex} "
        f"({out[out.excluded != ''].excluded.value_counts().to_dict()})")


def status():
    s = pd.read_csv(os.path.join(D, "G_download_status.csv"))
    sp = pd.read_csv(os.path.join(D, "G_split.csv"))
    s = s.merge(sp[["assembly", "ogt", "set"]], on="assembly")
    print(s.groupby(["set", "status"]).size())
    print("hot (>=50C) by status:\n", s[s.ogt >= 50].groupby("status").size())
    print(f"transferred {s.bytes.sum() / 1e9:.2f} GB")


if __name__ == "__main__":
    step = sys.argv[1] if len(sys.argv) > 1 else ""
    if step == "split":
        split()
    elif step == "download":
        download(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif step == "status":
        status()
    elif step == "signatures":
        signatures()
    else:
        print(__doc__)
