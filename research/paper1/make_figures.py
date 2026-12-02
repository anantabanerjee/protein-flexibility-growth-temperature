#!/usr/bin/env python3
"""Paper 1 figures. Reads existing result tables only; writes paper1/figures/*.pdf and *.png (300 dpi).

fig1_ancestry            tpiA raw trend (all prokaryotes) vs Bacteria only
fig2_forest              within-phylum slopes of the 11 families, with pooled rows
fig3_motion_chemistry    slow-motion similarity per family; charged and proline slopes
fig4_validation          AlphaFold vs crystal compliance
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RESEARCH = os.path.dirname(HERE)
DATA = os.path.join(RESEARCH, "data")
VAL = os.path.join(RESEARCH, "validation")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)


def load_tpiA():
    """Figure 1 input: the committed tpiA pilot table, Bacteria + Archaea only.

    Same row filter as analyze.load() (minus its taxonomy merge, which fig1 does
    not use), so it needs no file outside the repository's committed tables.
    """
    cols = ["ogt", "n", "compliance", "compliance_median", "contacts", "rg"]
    df = pd.read_csv(os.path.join(DATA, "pilot_tpiA.csv"))
    df = df[df.domain.isin(["Bacteria", "Archaea"])].copy()
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=cols)
    df = df[(df[cols[1:]] > 0).all(axis=1)].reset_index(drop=True)
    df["T_K"] = df.ogt + 273.15
    return df, None

# Okabe-Ito colour-blind-safe palette
BLUE, ORANGE, GREEN, PINK = "#0072B2", "#D55E00", "#009E73", "#CC79A7"
YELLOW, SKY, BLACK = "#E69F00", "#56B4E9", "#000000"
GREY = "0.35"

HINGE = ["adk", "pgk", "frr"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("saved", name)


def ci_text(slope, lo, hi):
    def f(v):
        return ("+" if v >= 0 else "−") + f"{abs(v):.2f}"
    return f"{f(slope)} [{f(lo)}, {f(hi)}]"


def forest_order(pooled):
    fam = pooled[pooled.row_type == "family"].copy()
    fam["w"] = fam.ci_hi - fam.ci_lo
    return fam.sort_values("w").gene.tolist(), fam


# ----------------------------------------------------------------------------
# Figure 1: the ancestry trap, tpiA
# ----------------------------------------------------------------------------
def fig1():
    df, _ = load_tpiA()
    x = df.ogt.values
    y = np.log(df.compliance.values)
    lT = np.log(df.T_K.values)
    bac = (df.domain == "Bacteria").values
    arc = (df.domain == "Archaea").values

    summ = pd.read_csv(os.path.join(DATA, "pilot_summary.csv")).set_index("gene").loc["tpiA"]
    raw_txt = ci_text(summ.main_slope, summ.main_lo, summ.main_hi)
    bac_txt = ci_text(summ.bacteria_slope, summ.bacteria_lo, summ.bacteria_hi)
    print("tpiA raw slope (fit):", round(np.polyfit(lT, y, 1)[0], 4), "summary:", round(summ.main_slope, 4))
    print("tpiA Bacteria slope (fit):", round(np.polyfit(lT[bac], y[bac], 1)[0], 4),
          "summary:", round(summ.bacteria_slope, 4))

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
    ylim = (y.min() - 0.08, y.max() + 0.08)

    def panel(ax, mask_fit, label, stat_txt, n_txt, bacteria_only=False):
        if bacteria_only:
            ax.scatter(x[arc], y[arc], s=9, color="#BBBBBB", edgecolor="none", zorder=2)
        elif arc.any():
            ax.scatter(x[arc], y[arc], s=9, color=ORANGE, edgecolor="none", alpha=0.9, zorder=3)
        ax.scatter(x[bac], y[bac], s=9, color=BLUE, edgecolor="none", alpha=0.8, zorder=3)
        b, a = np.polyfit(lT[mask_fit], y[mask_fit], 1)
        xs = np.linspace(x[mask_fit].min(), x[mask_fit].max(), 200)
        ax.plot(xs, a + b * np.log(xs + 273.15), color=BLACK, lw=1.1, zorder=4)
        ax.set_xlabel("Growth temperature (°C)")
        ax.set_ylim(*ylim)
        ax.set_xlim(0, 105)
        ax.text(0.03, 0.97, stat_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.5)
        ax.text(0.03, 0.86, n_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7, color=GREY)
        ax.text(-0.13, 1.02, label, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

    panel(axes[0], np.ones(len(x), bool), "A",
          f"Slope (all prokaryotes)\n{raw_txt}",
          f"{len(x)} species: {bac.sum()} Bacteria, {arc.sum()} Archaea")
    axes[0].set_ylabel("Flexibility, ln(compliance)")
    axes[0].text(0.62, 0.10, "Archaea", color=ORANGE, transform=axes[0].transAxes, fontsize=8, fontweight="bold")
    axes[0].text(0.03, 0.12, "Bacteria", color=BLUE, transform=axes[0].transAxes, fontsize=8, fontweight="bold")

    panel(axes[1], bac, "B",
          f"Slope (Bacteria only)\n{bac_txt}",
          f"{bac.sum()} Bacteria species",
          bacteria_only=True)
    axes[1].tick_params(labelleft=False)
    axes[1].text(0.62, 0.10, "Archaea (not in fit)", color="#8C8C8C", transform=axes[1].transAxes,
                 fontsize=7.5)

    fig.subplots_adjust(left=0.1, right=0.98, bottom=0.17, top=0.9, wspace=0.08)
    save(fig, "fig1_ancestry")


# ----------------------------------------------------------------------------
# Figure 2: forest plot of within-phylum slopes
# ----------------------------------------------------------------------------
def fig2():
    p = pd.read_csv(os.path.join(DATA, "pooled_summary.csv"))
    order, fam = forest_order(p)
    fam = fam.set_index("gene")
    pool_all = p[(p.row_type == "pooled_DL_normal") & (p.analysis == "all11")].iloc[0]
    pool_ex = p[(p.row_type == "pooled_DL_normal") & (p.analysis == "excl_hinge")].iloc[0]

    fig, ax = plt.subplots(figsize=(3.5, 3.9))
    rows = []  # (y, label)
    ys = list(range(len(order)))
    ypos = {g: len(order) - 1 - i for i, g in enumerate(order)}  # narrowest CI at top
    gap_y = -1.0
    pooled_y = {"all11": -2.0, "excl": -3.0}

    for g in order:
        r = fam.loc[g]
        y = ypos[g]
        ax.hlines(y, r.ci_lo, r.ci_hi, color=BLUE if g not in HINGE else ORANGE, lw=1.3, zorder=2)
        if g in HINGE:
            ax.plot(r.slope, y, marker="D", ms=4.2, mfc="white", mec=ORANGE, mew=1.1, zorder=3)
            lab = f"{g} (hinge), n = {int(r.n_species)}"
        else:
            ax.plot(r.slope, y, marker="o", ms=4.0, color=BLUE, mec=BLUE, zorder=3)
            lab = f"{g}, n = {int(r.n_species)}"
        rows.append((y, lab))

    # pooled rows (Hartung-Knapp CIs, as in the draft)
    for key, row, lab in (("all11", pool_all, "All 11 families, pooled"),
                          ("excl", pool_ex, "8 non-hinge families, pooled")):
        y = pooled_y[key]
        ax.hlines(y, row.ci_hk_lo, row.ci_hk_hi, color=BLACK, lw=1.3, zorder=2)
        ax.plot(row.slope, y, marker="s", ms=4.6, color=BLACK, zorder=3)
        rows.append((y, lab))

    ax.axvline(0, color=GREY, ls="--", lw=0.8, zorder=1)
    ax.axvline(-1, color=GREY, ls=":", lw=0.9, zorder=1)
    ax.axhline((pooled_y["all11"] + gap_y) / 2 + 0.0, color="0.75", lw=0.5, zorder=0)  # separator
    ax.set_xlim(-1.15, 1.5)
    ax.set_ylim(-3.5, len(order) - 0.5)
    ax.set_yticks([yy for yy, _ in rows])
    ax.set_yticklabels([lab for _, lab in rows])
    for tl, (_, lab) in zip(ax.get_yticklabels(), rows):
        if "pooled" in lab:
            tl.set_fontweight("bold")
    ax.set_xlabel("Within-phylum slope of ln(compliance)\non ln(T)")
    ax.set_xticks([-1, -0.5, 0, 0.5, 1, 1.5])
    ax.grid(axis="x", color="0.92", lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.text(-1, len(order) - 0.2, "corresponding states (−1)", ha="right", va="bottom", fontsize=6.8,
            color=GREY, clip_on=False)
    ax.text(0, len(order) - 0.2, " no compensation (0)", ha="left", va="bottom", fontsize=6.8,
            color=GREY, clip_on=False)
    fig.subplots_adjust(left=0.42, right=0.97, top=0.9, bottom=0.14)
    save(fig, "fig2_forest")


# ----------------------------------------------------------------------------
# Figure 3: motion similarity and composition
# ----------------------------------------------------------------------------
def fig3():
    m = pd.read_csv(os.path.join(DATA, "motion_summary.csv"))
    p = pd.read_csv(os.path.join(DATA, "pooled_summary.csv"))
    order, _ = forest_order(p)
    fams = order  # same row order as figure 2
    sim = m[m.outcome == "similarity_z"].set_index("gene")

    def get(outcome):
        return m[m.outcome == outcome].set_index("gene")

    charged, pro = get("charged"), get("pro")
    pool_c = m[(m.gene == "POOLED_all11") & (m.outcome == "charged")].iloc[0]
    pool_p = m[(m.gene == "POOLED_all11") & (m.outcome == "pro")].iloc[0]

    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.3), gridspec_kw={"width_ratios": [1.15, 1, 1]})
    ypos = {g: len(fams) - 1 - i for i, g in enumerate(fams)}
    pooled_y = -1.8

    # Left: median slow-motion similarity per family
    ax = axes[0]
    for g in fams:
        y = ypos[g]
        ax.plot([0.9, sim.loc[g, "median_similarity"]], [y, y], color="0.85", lw=0.8, zorder=1)
        ax.plot(sim.loc[g, "median_similarity"], y, marker="o", ms=4.2, color=GREEN, zorder=3)
    ax.set_xlim(0.9, 1.0)
    ax.set_xticks([0.9, 0.92, 0.94, 0.96, 0.98, 1.0])
    ax.set_ylim(pooled_y - 0.6, len(fams) - 0.4)
    ax.set_yticks([ypos[g] for g in fams])
    ax.set_yticklabels([f"{g} ({'hinge' if g in HINGE else 'n=' + str(int(sim.loc[g, 'N_species']))})"
                        if g in HINGE else g for g in fams])
    for tl, g in zip(ax.get_yticklabels(), fams):
        if g in HINGE:
            tl.set_color(GREY)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Median similarity of slow motion\nto family shape (1 = identical)")
    ax.text(-0.36, 1.02, "A", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

    # Middle and right: forests for charged and proline fraction
    for ax, tab, pool, title_lab, letter in (
        (axes[1], charged, pool_c, "Charged residues (D, E, K, R)", "B"),
        (axes[2], pro, pool_p, "Proline", "C"),
    ):
        ax.axvline(0, color=GREY, ls="--", lw=0.8, zorder=1)
        ax.grid(axis="x", color="0.92", lw=0.5, zorder=0)
        for g in fams:
            y = ypos[g]
            r = tab.loc[g]
            ax.hlines(y, r.lo, r.hi, color=ORANGE if g in HINGE else BLUE, lw=1.3, zorder=2)
            if g in HINGE:
                ax.plot(r.slope, y, marker="D", ms=4.0, mfc="white", mec=ORANGE, mew=1.0, zorder=3)
            else:
                ax.plot(r.slope, y, marker="o", ms=3.8, color=BLUE, zorder=3)
        ax.hlines(pooled_y, pool.lo, pool.hi, color=BLACK, lw=1.3, zorder=2)
        ax.plot(pool.slope, pooled_y, marker="s", ms=4.6, color=BLACK, zorder=3)
        ax.set_ylim(pooled_y - 0.6, len(fams) - 0.4)
        ax.set_yticks([])
        ax.set_xlabel(f"{title_lab}\nslope per unit ln(T)")
        ax.text(-0.14, 1.02, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        ax.tick_params(axis="y", length=0)
        ax.text(0.97, pooled_y, "pooled", transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=6.8, color=BLACK)
    axes[1].set_xlim(-0.35, 0.45)
    axes[2].set_xlim(-0.1, 0.2)
    axes[1].set_xticks([-0.3, 0, 0.3])
    axes[2].set_xticks([-0.1, 0, 0.1, 0.2])
    fig.subplots_adjust(left=0.2, right=0.985, top=0.92, bottom=0.2, wspace=0.42)
    save(fig, "fig3_motion_chemistry")


# ----------------------------------------------------------------------------
# Figure 4: validation, AlphaFold vs crystal
# ----------------------------------------------------------------------------
def fig4():
    v = pd.read_csv(os.path.join(VAL, "validation_results.csv"))
    r_all, _ = stats.pearsonr(v.compliance_crystal, v.compliance_af)
    print(f"validation: n = {len(v)}, overall Pearson r = {r_all:.3f}")
    colours = {"tpiA": BLUE, "adk": ORANGE, "rnhA": GREEN, "pgk": PINK, "ndk": YELLOW}
    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    lo = min(v.compliance_crystal.min(), v.compliance_af.min()) - 0.01
    hi = max(v.compliance_crystal.max(), v.compliance_af.max()) + 0.01
    ax.plot([lo, hi], [lo, hi], color=GREY, ls="--", lw=0.8, zorder=1)
    handles = []
    for fam in ["tpiA", "adk", "rnhA", "pgk", "ndk"]:
        g = v[v.family == fam]
        if g.empty:
            continue
        ax.scatter(g.compliance_crystal, g.compliance_af, s=18, color=colours[fam], edgecolor="white",
                   linewidth=0.3, zorder=3)
        if len(g) > 2:
            r = stats.pearsonr(g.compliance_crystal, g.compliance_af)[0]
            lab = f"{fam} (n = {len(g)}, r = {r:.2f})"
        else:
            lab = f"{fam} (n = {len(g)}, r not defined)"
        handles.append(plt.Line2D([], [], ls="", marker="o", ms=4.5, color=colours[fam], label=lab))
    handles.append(plt.Line2D([], [], color=GREY, ls="--", lw=0.8, label="identity line"))
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Compliance from crystal structure")
    ax.set_ylabel("Compliance from AlphaFold model")
    ax.legend(handles=handles, frameon=False, loc="upper left", handletextpad=0.3, borderaxespad=0.2)
    fig.subplots_adjust(left=0.16, right=0.97, bottom=0.14, top=0.97)
    save(fig, "fig4_validation")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
