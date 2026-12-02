"""Stage 0 feasibility count for the repeatability project (opportunity 1).

Counts candidate independent temperature contrasts in the growth-temperature
table, using taxonomy only (no protein data, no tree).

Rule, fixed before any protein is looked at:
  A contrast is one pair of bacterial species inside the same genus (or, for the
  looser count, the same taxonomic family but different genera).
  heat contrast: warm member >= 45 C, cool member between 20 and 40 C, gap >= 20 C
  cold contrast: cold member <= 20 C, reference member between 25 and 40 C, gap >= GAP_COLD
One contrast per genus (or per family), so contrasts do not share branches as
long as genera are natural groups.

Usage: ../.venv/bin/python stage0_contrasts.py [--proteomes]
  --proteomes also asks UniProt which candidate species have a proteome
Outputs: data/stage0_candidates.csv, data/stage0_contrasts.csv
"""
import os
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
WARM_MIN, COOL_LO, COOL_HI, GAP_HEAT = 45, 20, 40, 20
COLD_MAX, REF_LO, REF_HI = 20, 25, 40
DEFAULTS = {28, 30, 37}


def candidates(d, level, gap_cold):
    rows = []
    for gid, g in d.groupby(level):
        warm = g[g.temperature >= WARM_MIN]
        cool = g[(g.temperature >= COOL_LO) & (g.temperature <= COOL_HI)]
        if len(warm) and len(cool) and warm.temperature.max() - cool.temperature.min() >= GAP_HEAT:
            rows.append(dict(level=level, group=gid, direction="heat", n_focal=len(warm), n_ref=len(cool),
                             focal_T=warm.temperature.max(), ref_T=cool.temperature.min()))
        cold = g[g.temperature <= COLD_MAX]
        ref = g[(g.temperature >= REF_LO) & (g.temperature <= REF_HI)]
        if len(cold) and len(ref) and ref.temperature.max() - cold.temperature.min() >= gap_cold:
            rows.append(dict(level=level, group=gid, direction="cold", n_focal=len(cold), n_ref=len(ref),
                             focal_T=cold.temperature.min(), ref_T=ref.temperature.max()))
    return pd.DataFrame(rows)


def has_proteome(taxid, session):
    url = "https://rest.uniprot.org/proteomes/search"
    for attempt in range(4):
        try:
            r = session.get(url, params=dict(query=f"(taxonomy_id:{taxid})", fields="upid,protein_count",
                                             format="tsv", size=5), timeout=30)
            if r.status_code == 200:
                lines = r.text.strip().split("\n")[1:]
                counts = [int(x.split("\t")[1]) for x in lines if x.strip()]
                return max(counts) if counts else 0
        except Exception:
            pass
        time.sleep(2 * (attempt + 1))
    return -1


def main():
    d = pd.read_csv(os.path.join(DATA, "temperature_data.tsv"), sep="\t")
    d = d[d.domain == "Bacteria"].dropna(subset=["genus", "family"]).copy()
    print(f"Bacteria with genus and family: {len(d)}")
    for gap_cold in (15, 20):
        gen = candidates(d, "genus", gap_cold)
        fam = candidates(d, "family", gap_cold)
        print(f"\ncold gap >= {gap_cold} C")
        for name, t in (("genus", gen), ("family", fam)):
            print(f"  {name}-level groups: heat {int((t.direction == 'heat').sum())}, "
                  f"cold {int((t.direction == 'cold').sum())}")
    gen = candidates(d, "genus", 15)
    fam = candidates(d, "family", 15)
    # family-level contrasts that add something: family has no genus-level contrast in that direction
    g2f = d.drop_duplicates("genus").set_index("genus").family
    for direction in ("heat", "cold"):
        gfam = set(g2f.loc[gen[gen.direction == direction].group])
        extra = [f for f in fam[fam.direction == direction].group if f not in gfam]
        print(f"{direction}: {len(gfam)} families already hold a genus-level contrast; "
              f"{len(extra)} further families could add one between genera")
    # phylum spread
    g2p = d.drop_duplicates("genus").set_index("genus").phylum
    for direction in ("heat", "cold"):
        ph = g2p.loc[gen[gen.direction == direction].group].value_counts()
        print(f"{direction} genus-level contrasts by phylum id: {ph.to_dict()}")
    # default-temperature dependence of the reference member
    gen.to_csv(os.path.join(DATA, "stage0_contrasts.csv"), index=False)

    if "--proteomes" not in sys.argv:
        return
    import requests
    s = requests.Session()
    rows = []
    for _, c in gen.iterrows():
        g = d[d.genus == c.group]
        if c.direction == "heat":
            focal = g[g.temperature >= WARM_MIN]
            ref = g[(g.temperature >= COOL_LO) & (g.temperature <= COOL_HI)]
            ref = ref.sort_values("temperature").head(6)
            focal = focal.sort_values("temperature", ascending=False).head(6)
        else:
            focal = g[g.temperature <= COLD_MAX].sort_values("temperature").head(6)
            ref = g[(g.temperature >= REF_LO) & (g.temperature <= REF_HI)]
            ref = ref.sort_values("temperature", ascending=False).head(6)
        for role, sub in (("focal", focal), ("ref", ref)):
            for _, r in sub.iterrows():
                n = has_proteome(int(r.taxid), s)
                rows.append(dict(genus=c.group, direction=c.direction, role=role, organism=r.organism,
                                 taxid=int(r.taxid), temperature=r.temperature, proteome_proteins=n))
                time.sleep(0.15)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "stage0_candidates.csv"), index=False)
    print(f"\nqueried {len(out)} species; lookup failures {(out.proteome_proteins < 0).sum()}")
    for direction in ("heat", "cold"):
        o = out[(out.direction == direction) & (out.proteome_proteins >= 1000)]
        usable = 0
        usable_gap = 0
        for gname, gg in o.groupby("genus"):
            f, r = gg[gg.role == "focal"], gg[gg.role == "ref"]
            if len(f) and len(r):
                usable += 1
                gap = (f.temperature.max() - r.temperature.min()) if direction == "heat" \
                    else (r.temperature.max() - f.temperature.min())
                need = GAP_HEAT if direction == "heat" else 15
                usable_gap += gap >= need
        print(f"{direction}: genera with a proteome (>=1000 proteins) on both sides: {usable}; "
              f"still meeting the temperature gap: {usable_gap}")


if __name__ == "__main__":
    main()
