"""Figures 1-3 for paper 1. Run: ../.venv/bin/python paper1_figures.py (from research/)."""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
                     "font.size": 8, "pdf.fonttype": 42})

ACCENT = "#0072B2"
DARK, MID, LIGHT = "#222222", "#777777", "#EDEDED"
C_EXP, C_CON, C_TREE = "#E69F00", "#0072B2", "#009E73"   # Okabe-Ito


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- Fig 1
def fig1():
    fig, ax = plt.subplots(figsize=(180 * MM, 95 * MM))
    ax.set_xlim(0, 100); ax.set_ylim(0, 56); ax.axis("off")

    stages = [
        ("Exploratory", "11 families, 3,317 proteins", "analysis choices made\nwhile looking", LIGHT, MID),
        ("Pre-specified", "57 held-out families,\n10,049 proteins", "12 tests fixed in advance", LIGHT, MID),
        ("Tree-based check", "all 68 families, 480 tips", "species tree + genome GC", ACCENT, ACCENT),
    ]
    w, h, y0 = 28, 17, 36
    xs = [2, 36, 70]
    for x, (t, n, d, fc, ec) in zip(xs, stages):
        accent = fc == ACCENT
        ax.add_patch(FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0.3,rounding_size=1.5",
                                    fc=fc, ec=ec, lw=1.2))
        tc = "white" if accent else DARK
        ax.text(x + w / 2, y0 + h - 3.2, t, ha="center", va="center", fontsize=9.5,
                fontweight="bold", color=tc)
        ax.text(x + w / 2, y0 + h - 7.6, n, ha="center", va="center", fontsize=8.5, color=tc)
        ax.text(x + w / 2, y0 + 3.6, d, ha="center", va="center", fontsize=8, color=tc,
                linespacing=1.2)
    for a, b in [(xs[0] + w + 0.6, xs[1] - 0.6), (xs[1] + w + 0.6, xs[2] - 0.6)]:
        ax.add_patch(FancyArrowPatch((a, y0 + h / 2), (b, y0 + h / 2), arrowstyle="-|>",
                                     mutation_scale=14, lw=1.4, color=DARK))

    # ancestry-control row
    ax.text(50, 30.5, "Ancestry-control levels (nested, from weakest to strictest)",
            ha="center", va="center", fontsize=8.5, color=DARK, style="italic")
    levels = [("L1", "all prokaryotes,\nsimple slope"),
              ("L2", "Bacteria,\nlength filter"),
              ("L3", "within phylum"),
              ("L4", "within taxonomic\nfamily")]
    lw_, lh, ly = 21, 15, 9
    lx = [2.5, 27.5, 52.5, 77.5]
    for i, (x, (k, d)) in enumerate(zip(lx, levels)):
        ax.add_patch(FancyBboxPatch((x, ly), lw_, lh, boxstyle="round,pad=0.3,rounding_size=1.2",
                                    fc="white", ec=MID, lw=1.0))
        ax.text(x + lw_ / 2, ly + lh - 3.6, k, ha="center", va="center", fontsize=11,
                fontweight="bold", color=ACCENT)
        ax.text(x + lw_ / 2, ly + 4.6, d, ha="center", va="center", fontsize=7.8, color=DARK,
                linespacing=1.2)
        if i < 3:
            ax.add_patch(FancyArrowPatch((x + lw_ + 0.5, ly + lh / 2), (lx[i + 1] - 0.5, ly + lh / 2),
                                         arrowstyle="-|>", mutation_scale=10, lw=1.0, color=MID))
    ax.add_patch(FancyArrowPatch((2.5, 5.2), (98.5, 5.2), arrowstyle="-|>", mutation_scale=10,
                                 lw=0.9, color=MID))
    ax.text(50, 2.2, "more of the shared-ancestry signal removed", ha="center", va="center",
            fontsize=7.8, color=MID)
    save(fig, "paper1_fig1_design")


# ---------------------------------------------------------------- Fig 2
LABELS = {"ivywrel": "IVYWREL fraction", "cvp_bias": "charged minus polar",
          "frac_pro": "proline fraction", "salt_bridges_per100": "salt bridges per 100 residues",
          "contacts_per_res": "contacts per residue",
          "rg_over_n13": "radius of gyration / n$^{1/3}$",
          "rel_contact_order": "relative contact order", "frac_charged": "charged fraction",
          "ek_qh": "(E+K)/(Q+H)", "frac_ala": "alanine fraction"}
PANEL_A = ["ivywrel", "cvp_bias", "frac_pro", "salt_bridges_per100"]
PANEL_B = ["contacts_per_res", "rg_over_n13", "rel_contact_order"]
PANEL_C = ["frac_charged", "ek_qh", "frac_ala"]
XLAB = "slope (within-family SD per 10 °C)"


def fig2():
    data = os.path.join(HERE, "data")
    ex = pd.read_csv(os.path.join(data, "confirm_exploratory_primary.csv")).set_index("quantity")
    co = pd.read_csv(os.path.join(data, "confirm_confirmatory_primary.csv")).set_index("quantity")
    tr = pd.read_csv(os.path.join(data, "tree_summary.csv"))
    tr = tr[(tr.set == "all") & (tr.version == "B")].set_index("quantity")
    sp = pd.read_csv(os.path.join(data, "tree_cluster.csv")).set_index("quantity")   # species-level intervals
    table = []  # (quantity, stage, est, lo, hi)

    def rec(q, stage, est, lo=None, hi=None):
        table.append((q, stage, est, lo, hi))

    fig, axes = plt.subplots(3, 1, figsize=(180 * MM, 195 * MM),
                             gridspec_kw={"height_ratios": [4, 3, 3.3], "hspace": 0.55})
    off = {"exploratory": 0.24, "confirmatory": 0.0, "tree": -0.24}
    col = {"exploratory": C_EXP, "confirmatory": C_CON, "tree": C_TREE}
    mk = {"exploratory": "o", "confirmatory": "s", "tree": "D"}

    def interval_panel(ax, quants, ivl, title):
        for i, q in enumerate(quants):
            y = len(quants) - 1 - i
            for stage, df in (("exploratory", ex), ("confirmatory", co)):
                r = df.loc[q]
                est, lo, hi = r.est, r.lo, r.hi
                ax.plot([lo, hi], [y + off[stage]] * 2, color=col[stage], lw=1.8, solid_capstyle="butt")
                ax.plot(est, y + off[stage], mk[stage], color=col[stage], ms=5.5, mec="white", mew=0.5)
                rec(q, stage, est, lo, hi)
            r = tr.loc[q]
            lo, hi = (r.lo95, r.hi95) if ivl == 95 else (r.lo90, r.hi90)
            s_ = sp.loc[q]
            slo, shi = (s_.lo95, s_.hi95) if ivl == 95 else (s_.lo90, s_.hi90)
            ax.plot([slo, shi], [y + off["tree"]] * 2, color=col["tree"], lw=0.8, solid_capstyle="butt")
            ax.plot([lo, hi], [y + off["tree"]] * 2, color=col["tree"], lw=2.6, solid_capstyle="butt")
            rec(q, "tree, species-level", r.est, slo, shi)
            ax.plot(r.est, y + off["tree"], mk["tree"], color=col["tree"], ms=5, mec="white", mew=0.5)
            rec(q, "tree", r.est, lo, hi)
        n = len(quants)
        ax.set_yticks(range(n)); ax.set_yticklabels([LABELS[q] for q in quants][::-1])
        ax.set_ylim(-0.6, n - 0.4)
        ax.axvline(0, color=DARK, lw=0.8, ls="--", zorder=0)
        ax.set_title(title, loc="left", fontsize=9, fontweight="bold")
        ax.set_xlabel(XLAB)
        ax.tick_params(axis="y", length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color="#DDDDDD", lw=0.5, zorder=0)
        ax.set_axisbelow(True)

    axA, axB, axC = axes
    interval_panel(axA, PANEL_A, 95, "A  Persist under control (T3; 95% intervals)")
    axA.set_xlim(-0.02, 0.30)
    interval_panel(axB, PANEL_B, 90, "B  Compactness: equivalence test (T4; 90% intervals)")
    axB.axvspan(-0.05, 0.05, color="#CCCCCC", alpha=0.55, zorder=0, lw=0)
    axB.text(0.0, 2.52, "equivalence band ±0.05", ha="center", va="bottom", fontsize=7, color=MID)
    axB.set_xlim(-0.11, 0.11); axB.set_ylim(-0.6, 2.95)

    # Panel C
    for i, q in enumerate(PANEL_C):
        y = len(PANEL_C) - 1 - i
        l1, l4 = co.loc[q, "L1"], co.loc[q, "L4"]
        axC.add_patch(FancyArrowPatch((l1, y + 0.12), (l4, y + 0.12), arrowstyle="-|>",
                                      mutation_scale=10, lw=1.3, color=MID, shrinkA=4, shrinkB=4))
        axC.plot(l1, y + 0.12, "o", color="white", mec=DARK, mew=1.4, ms=6.5, zorder=3)
        axC.plot(l4, y + 0.12, "o", color=DARK, ms=6, zorder=3)
        t = tr.loc[q]
        axC.plot(t.est, y - 0.2, "D", color=C_TREE, ms=5.5, mec="white", mew=0.5, zorder=3)
        rec(q, "confirmatory L1 (naive)", l1)
        rec(q, "confirmatory L4 (within family)", l4)
        rec(q, "tree", t.est)
    axC.set_yticks(range(3)); axC.set_yticklabels([LABELS[q] for q in PANEL_C][::-1])
    axC.set_ylim(-0.6, 2.6); axC.set_xlim(-0.26, 0.38)
    axC.axvline(0, color=DARK, lw=0.8, ls="--", zorder=0)
    axC.set_title("C  Shrink under ancestry control (T2; naive vs within-family, no intervals)", loc="left",
                  fontsize=9, fontweight="bold")
    axC.set_xlabel(XLAB); axC.tick_params(axis="y", length=0)
    for s in ("top", "right"):
        axC.spines[s].set_visible(False)
    axC.grid(axis="x", color="#DDDDDD", lw=0.5, zorder=0); axC.set_axisbelow(True)

    h1 = [Line2D([], [], color=col[s], marker=mk[s], lw=1.8, ms=5.5, label=lab) for s, lab in
          (("exploratory", "Exploratory (11 families)"), ("confirmatory", "Confirmatory (57 families)"),
           ("tree", "Tree-based, with GC (68 families); thin line = species-level interval"))]
    h2 = [Line2D([], [], color="white", marker="o", mec=DARK, mew=1.4, lw=0, ms=6, label="Panel C: naive slope (L1)"),
          Line2D([], [], color=DARK, marker="o", lw=0, ms=6, label="Panel C: within family (L4)")]
    fig.legend(handles=h1 + h2, loc="lower center", ncol=2, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.045))
    save(fig, "paper1_fig2_forest")
    return table


# ---------------------------------------------------------------- Fig 3
def fig3():
    # Values from `tree.py --selftest`: 300 simulated traits drifting along the real tree
    # (260 tips), no temperature effect; false-alarm rate at the 5% level.
    st = pd.read_csv(os.path.join(HERE, "data", "tree_selftest.csv")).set_index("method")
    names = {"ordinary regression": "Ordinary\nregression", "tree-based": "Tree-based\nmodel"}
    rates = {names[m]: st.loc[m, "rate"] for m in names}
    err = [[st.loc[m, "rate"] - st.loc[m, "lo95"] for m in names], [st.loc[m, "hi95"] - st.loc[m, "rate"] for m in names]]
    fig, ax = plt.subplots(figsize=(90 * MM, 80 * MM))
    bars = ax.bar(list(rates), list(rates.values()), width=0.55, color=[MID, ACCENT], yerr=err,
                  error_kw=dict(ecolor=DARK, lw=1, capsize=3))
    ax.axhline(0.05, color=DARK, ls="--", lw=1.1)
    ax.text(0.5, 0.06, "nominal 0.05", ha="center", va="bottom", fontsize=7.5, color=DARK)
    for b, v in zip(bars, rates.values()):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.075, f"{v:.2g}", ha="center", va="bottom",
                fontsize=9, fontweight="bold")
    ax.set_ylim(0, 0.72)
    ax.set_ylabel("false-alarm rate at the 5% level")
    ax.set_title(f"No true temperature effect\n({int(st.simulations.iloc[0])} simulations, {int(st.tips.iloc[0])} tips; bars: exact 95% intervals)", fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    save(fig, "paper1_fig3_selftest")


if __name__ == "__main__":
    fig1()
    tab = fig2()
    fig3()
    print("quantity\tstage\test\tlo\thi")
    for q, s, e, lo, hi in tab:
        f = lambda v: "" if v is None else f"{v:.4f}"
        print(f"{q}\t{s}\t{e:.4f}\t{f(lo)}\t{f(hi)}")
