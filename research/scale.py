"""Scaled-up pilot: one gene family at a time, resumable, with a download byte cap.

Usage:  ../.venv/bin/python scale.py GENE [GENE ...] [--max-species 200] [--force]

Same steps as pilot.py (UniProt family, growth temperature match, AlphaFold model, pLDDT
filter, Gaussian network model), with these differences:
- one protein per species (the first Swiss-Prot entry whose model passes QC is used);
- if a gene has more species than --max-species, every species with growth temperature
  <= 20 C or >= 50 C is kept, and the rest are filled with a fixed-seed random sample
  of the other species;
- models are fetched one at a time through pilot.get_retry (same 429/5xx backoff);
  pilot.fetch_model itself is not used because it cannot check the byte cap before
  writing. Downloads follow the same URLs and the same 0.3 s pause as pilot.fetch_model;
- every NEW file written to data/af adds to the running total in data/scale_bytes.txt;
  the run stops cleanly before that total would pass 2,600,000,000 bytes;
- a gene whose data/pilot_<gene>.csv exists is skipped unless --force; cached models are
  reused; one line per gene goes to logs/scale.log.

Columns: the pilot.py columns (acc, organism, taxid, domain, ogt, n, plddt, compliance,
compliance_median, contacts, rg), plus length_full (all residues) and plddt_all (mean pLDDT
over all residues; identical to plddt, which pilot.py already computed over all residues).
No phylum column: analyze.load() merges phylum from temperature_data.tsv itself, and a
phylum column in the CSV would become phylum_x / phylum_y there and break short.py.
"""
import argparse
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pilot as P  # noqa: E402  (reuse helpers; pilot.py is not edited)

CAP_BYTES = 2_600_000_000
COLD, HOT = 20, 50
PAUSE = 0.5                     # seconds between UniProt family queries
SEED = 0
DATA = os.path.join(HERE, "data")
BYTES_FILE = os.path.join(DATA, "scale_bytes.txt")
LOG_FILE = os.path.join(HERE, "logs", "scale.log")
AF_API = "https://alphafold.ebi.ac.uk/api/prediction/"


class ByteCap(Exception):
    pass


def read_total():
    if os.path.exists(BYTES_FILE):
        with open(BYTES_FILE) as f:
            return int(f.read().strip() or 0)
    return 0


def write_total(total):
    tmp = BYTES_FILE + ".part"
    with open(tmp, "w") as f:
        f.write(str(total) + "\n")
    os.replace(tmp, BYTES_FILE)


def log(line):
    os.makedirs(os.path.dirname(LOG_FILE), exist_ok=True)
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
    with open(LOG_FILE, "a") as f:
        f.write(f"{stamp} {line}\n")
    print(line)


def get_model(acc, state):
    """Return (path, status). status: cached | new | no_model | failed.
    Raises ByteCap before writing a new file that would take the total past CAP_BYTES."""
    path = os.path.join(P.AF_DIR, f"{acc}.pdb")
    if os.path.exists(path):
        return path, "cached"
    try:
        r = P.get_retry(AF_API + acc)
        if r is None:
            return None, "failed (prediction API kept failing after retries)"
        if r.status_code == 404:
            return None, "no_model"
        if r.status_code != 200:
            return None, f"failed (prediction API HTTP {r.status_code})"
        js = r.json()
        if not js:
            return None, "no_model"
        pdb = P.get_retry(js[0]["pdbUrl"])
        if pdb is None or pdb.status_code != 200:
            return None, "failed (model download failed)"
        size = len(pdb.content)
        if state["total"] + size > CAP_BYTES:
            raise ByteCap()
        tmp = path + ".part"
        with open(tmp, "wb") as f:
            f.write(pdb.content)
        os.replace(tmp, path)
        state["total"] += size
        state["new_bytes"] += size
        write_total(state["total"])
        time.sleep(0.3)
        return path, "new"
    except ByteCap:
        raise
    except Exception as exc:
        return None, f"failed ({type(exc).__name__}: {exc})"


def select_species(species, max_species, t_by_taxid):
    """species: taxid -> list of (acc, organism). Returns the taxids to fetch, sorted."""
    taxids = sorted(species)
    if len(taxids) <= max_species:
        return taxids, len(taxids)
    prio = [t for t in taxids if t_by_taxid[t] <= COLD or t_by_taxid[t] >= HOT]
    other = [t for t in taxids if t not in set(prio)]
    room = max(0, max_species - len(prio))
    rng = np.random.default_rng(SEED)
    pick = rng.choice(len(other), size=min(room, len(other)), replace=False) if room else []
    chosen = prio + [other[i] for i in pick]
    return sorted(chosen), len(prio)


def run_gene(gene, max_species, t_by_taxid, domain, state):
    t0 = time.time()
    fam = P.uniprot_family(gene)
    time.sleep(PAUSE)
    n_entries = len(fam)
    if n_entries == 0:
        log(f"gene={gene} entries=0 status=no_entries")
        return
    species = {}
    for _, r in fam.iterrows():
        ids = [int(x.split("(")[0].strip()) for x in r.iloc[4].split(",") if x.strip()]
        ids.append(int(r.iloc[1]))
        hit = next((i for i in reversed(ids) if i in t_by_taxid), None)
        if hit is not None:
            species.setdefault(hit, []).append((r.iloc[0], r.iloc[2]))
    n_with_temp = len(species)
    chosen, n_prio = select_species(species, max_species, t_by_taxid)
    bytes_before = state["new_bytes"]
    rows, n_model, n_nomodel, n_fail, n_lowq = [], 0, 0, 0, 0
    for taxid in chosen:
        for acc, organism in species[taxid]:          # one protein per species
            path, status = get_model(acc, state)      # ByteCap propagates to main
            if path is None:
                if status == "no_model":
                    n_nomodel += 1
                    print(f"  no AlphaFold model: {acc} (taxid {taxid})")
                else:
                    n_fail += 1
                    print(f"  DOWNLOAD FAILURE: {acc} (taxid {taxid}): {status}")
                continue
            n_model += 1
            xyz, pl = P.read_ca(path)
            keep = pl >= P.MIN_PLDDT
            if keep.mean() < 0.8 or keep.sum() < 50:
                n_lowq += 1
                continue
            msf, deg = P.gnm(xyz[keep])
            if msf is None:
                n_lowq += 1
                continue
            c = xyz[keep] - xyz[keep].mean(0)
            rows.append(dict(acc=acc, organism=organism, taxid=taxid, domain=domain[taxid],
                             ogt=t_by_taxid[taxid], n=int(keep.sum()), plddt=pl.mean(),
                             compliance=msf.mean(), compliance_median=np.median(msf),
                             contacts=deg.mean(), rg=np.sqrt((c ** 2).sum(1).mean()),
                             length_full=len(pl), plddt_all=pl.mean()))
            break                                      # this species is done
    df = pd.DataFrame(rows)
    out = os.path.join(DATA, f"pilot_{gene}.csv")
    tmp = out + ".part"
    df.to_csv(tmp, index=False)
    os.replace(tmp, out)
    secs = time.time() - t0
    new_mb = (state["new_bytes"] - bytes_before) / 1e6
    log(f"gene={gene} entries={n_entries} species_with_temp={n_with_temp} "
        f"species_selected={len(chosen)} (priority={n_prio}) models_found={n_model} "
        f"no_model={n_nomodel} failures={n_fail} low_plddt_or_gnm={n_lowq} kept={len(df)} "
        f"new_MB={new_mb:.1f} seconds={secs:.0f} status=ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="+")
    ap.add_argument("--max-species", type=int, default=200)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    os.makedirs(P.AF_DIR, exist_ok=True)
    temps = pd.read_csv(os.path.join(DATA, "temperature_data.tsv"), sep="\t")
    t_by_taxid = temps.groupby("taxid").temperature.mean().to_dict()
    first = temps.drop_duplicates("taxid").set_index("taxid")
    domain = first.domain.to_dict()

    total = read_total()
    state = dict(total=total, new_bytes=0)
    print(f"bytes written to data/af so far: {total:,} (cap {CAP_BYTES:,})")
    for gene in args.genes:
        out = os.path.join(DATA, f"pilot_{gene}.csv")
        if os.path.exists(out) and not args.force:
            log(f"gene={gene} status=skipped (pilot_{gene}.csv exists; use --force)")
            continue
        if state["total"] >= CAP_BYTES:
            log(f"gene={gene} status=STOPPED byte cap reached before start "
                f"(total {state['total']:,} bytes); CSV not written")
            return 2
        t0 = time.time()
        try:
            run_gene(gene, args.max_species, t_by_taxid, domain, state)
        except ByteCap:
            log(f"gene={gene} status=STOPPED byte cap {CAP_BYTES:,} would be exceeded "
                f"(total {state['total']:,} bytes); CSV not written, rerun later to resume; "
                f"seconds={time.time() - t0:.0f}")
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
