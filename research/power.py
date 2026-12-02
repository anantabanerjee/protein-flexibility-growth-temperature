"""Power analysis: how many species / families do we need to tell slope 0 from slope -1?

Usage:  ../.venv/bin/python power.py

The quantity we fit is the slope s of  ln(compliance) = a + s * ln(T_kelvin) + scatter.
Corresponding states with topology doing all the work predicts s = -1; "topology does
nothing" predicts s = 0.  We simulate fake families where we KNOW the true slope and see
how well an ordinary straight-line fit recovers it.

Simulated ingredients
- temperatures: real prokaryote growth temperatures from data/temperature_data.tsv, either
  sampled at random ("random") or with 25% of species forced to be extremes, >=50 C or <=20 C
  ("enriched").
- true slope s_true in {0, -0.25, -0.5, -1}
- scatter sigma in ln C (everything other than temperature that changes compliance)
- label noise: the growth temperature we are given differs from the true one by a Gaussian
  error with SD 0, 3 or 6 degrees C.  ln C is generated from the TRUE temperature, the fit
  uses the NOISY one.

Outputs: data/power_table.csv, data/power_pooled.csv, figures/power.png, and a printed summary.
"""
import os

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NSIM = 1000
SIZES = [50, 100, 200, 400, 800]
SLOPES = [0.0, -0.25, -0.5, -1.0]
SIGMAS = [0.05, 0.1, 0.2]
NOISES = [0.0, 3.0, 6.0]
SCENARIOS = ["random", "enriched"]
EXTREME_FRAC = 0.25
ALPHA = 0.05
# pooled case
S_FAMILY = 150
TAU = 0.3            # between-family SD of true slopes
TARGET_HALF = 0.15   # wanted 95% CI half-width of the pooled mean slope
POOL_MEAN = -0.5     # mean true slope used for the pooled simulation


def load_temps():
    t = pd.read_csv(os.path.join(HERE, "data", "temperature_data.tsv"), sep="\t")
    t = t[t.domain.isin(["Bacteria", "Archaea"])]
    return t.temperature.to_numpy(float)


def draw_temps(rng, pool, scenario, shape):
    """Growth temperatures in C.  shape = (number of simulations, species per simulation)."""
    if scenario == "random":
        return rng.choice(pool, size=shape)
    ext = pool[(pool >= 50) | (pool <= 20)]
    mid = pool[(pool < 50) & (pool > 20)]
    is_ext = rng.random(shape) < EXTREME_FRAC
    return np.where(is_ext, rng.choice(ext, size=shape), rng.choice(mid, size=shape))


def fit_slopes(x, y):
    """Straight-line fit for each row. Returns slope and its standard error."""
    n = x.shape[1]
    xc = x - x.mean(1, keepdims=True)
    yc = y - y.mean(1, keepdims=True)
    sxx = (xc ** 2).sum(1)
    b = (xc * yc).sum(1) / sxx
    resid = yc - b[:, None] * xc
    se = np.sqrt((resid ** 2).sum(1) / (n - 2) / sxx)
    return b, se


def simulate(rng, pool, scenario, s_true, sigma, noise, S, nsim=NSIM):
    t_true = draw_temps(rng, pool, scenario, (nsim, S))
    t_obs = t_true + rng.normal(0, noise, (nsim, S)) if noise > 0 else t_true
    x_true = np.log(t_true + 273.15)
    x_obs = np.log(np.clip(t_obs, -20, None) + 273.15)
    if np.ndim(s_true) == 0:
        s_true = np.full(nsim, s_true)
    y = s_true[:, None] * x_true + rng.normal(0, sigma, (nsim, S))
    b, se = fit_slopes(x_obs, y)
    return b, se, x_true, x_obs


def main_grid(pool):
    rng = np.random.default_rng(20261201)
    rows = []
    for sc in SCENARIOS:
        for s_true in SLOPES:
            for sigma in SIGMAS:
                for noise in NOISES:
                    for S in SIZES:
                        b, se, xt, xo = simulate(rng, pool, sc, s_true, sigma, noise, S)
                        tcrit = stats.t.ppf(1 - ALPHA / 2, S - 2)
                        rej0 = np.mean(np.abs(b / se) > tcrit)
                        rej1 = np.mean(np.abs((b + 1) / se) > tcrit)
                        # reliability ratio: theory (variance ratio) and what the fit actually shows
                        lam_theory = np.mean(xt.var(1, ddof=1)) / np.mean(xo.var(1, ddof=1))
                        rows.append(dict(
                            scenario=sc, s_true=s_true, sigma=sigma, label_noise_C=noise, S=S,
                            sd_T_C=np.mean(np.exp(xt).std(1, ddof=1)),
                            sd_lnT=np.mean(xt.std(1, ddof=1)),
                            mean_slope=b.mean(),
                            se_slope=b.std(ddof=1),            # empirical SE: spread of fitted slopes
                            mean_reported_se=se.mean(),
                            bias=b.mean() - s_true,
                            lambda_theory=lam_theory,
                            lambda_empirical=(b.mean() / s_true) if s_true != 0 else np.nan,
                            reject_slope0=rej0,                # = power if s_true != 0, false-alarm rate if s_true == 0
                            reject_slope_minus1=rej1,          # = power if s_true != -1, false-alarm rate if s_true == -1
                        ))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "data", "power_table.csv"), index=False, float_format="%.4g")
    return df


def pooled(pool):
    """F families of S_FAMILY species; each family's true slope ~ Normal(POOL_MEAN, TAU).
    Pooled estimate = plain average of the F fitted slopes, 95% CI = t * SD / sqrt(F).
    Smallest F whose average CI half-width is <= TARGET_HALF."""
    rng = np.random.default_rng(7)
    nfam = 20000
    Fs = np.arange(3, 401)
    rows, curves = [], {}
    for sc in SCENARIOS:
        for sigma in SIGMAS:
            for noise in NOISES:
                s_fam = rng.normal(POOL_MEAN, TAU, nfam)
                b, se, _, _ = simulate(rng, pool, sc, s_fam, sigma, noise, S_FAMILY, nsim=nfam)
                within_se = np.sqrt(np.mean((b - (b.mean() + (s_fam - s_fam.mean()) * np.cov(b, s_fam)[0, 1] / s_fam.var())) ** 2))
                half = np.empty(len(Fs))
                for i, F in enumerate(Fs):
                    samp = b[rng.integers(0, nfam, (NSIM, F))]
                    half[i] = np.mean(stats.t.ppf(0.975, F - 1) * samp.std(1, ddof=1) / np.sqrt(F))
                ok = np.where(half <= TARGET_HALF)[0]
                F_need = int(Fs[ok[0]]) if len(ok) else np.nan
                curves[(sc, sigma, noise)] = half
                rows.append(dict(scenario=sc, sigma=sigma, label_noise_C=noise, S=S_FAMILY, tau=TAU,
                                 sd_of_family_slopes=b.std(ddof=1), within_family_se=within_se,
                                 pooled_mean_slope=b.mean(), pooled_bias=b.mean() - POOL_MEAN,
                                 F_needed=F_need,
                                 F_formula=(1.96 * b.std(ddof=1) / TARGET_HALF) ** 2))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "data", "power_pooled.csv"), index=False, float_format="%.4g")
    return df, Fs, curves


def pilot_scatter():
    """Real scatter of ln(compliance) about its straight-line fit, prokaryotes only."""
    path = os.path.join(HERE, "data", "pilot_tpiA.csv")
    if not os.path.exists(path):
        return None
    d = pd.read_csv(path)
    d = d[d.domain.isin(["Bacteria", "Archaea"])]
    x = np.log(d.ogt.to_numpy() + 273.15)
    out = dict(n=len(d), sd_T_C=d.ogt.std(), sd_lnT=x.std(ddof=1),
               frac_extreme=float(((d.ogt >= 50) | (d.ogt <= 20)).mean()))
    for col in ["compliance", "compliance_median"]:
        y = np.log(d[col].to_numpy())
        r = stats.linregress(x, y)
        res = y - (r.intercept + r.slope * x)
        mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        # also after removing the length effect (ln N as a second predictor)
        X = np.c_[np.ones(len(d)), x, np.log(d.n.to_numpy())]
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        res2 = y - X @ beta
        out[col] = dict(slope=r.slope, se=r.stderr, resid_sd=res.std(ddof=2), resid_robust_sd=mad,
                        slope_len_adj=beta[1], resid_sd_len_adj=res2.std(ddof=3))
    return out


def figure(df, pf, Fs, curves, pilot):
    col = {0.05: "#1b9e77", 0.1: "#d95f02", 0.2: "#7570b3"}
    ls = {"random": "--", "enriched": "-"}
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))

    def sel(**kw):
        m = np.ones(len(df), bool)
        for k, v in kw.items():
            m &= np.isclose(df[k], v) if not isinstance(v, str) else (df[k] == v)
        return df[m].sort_values("S")

    # A: standard error of the slope
    a = ax[0, 0]
    for sc in SCENARIOS:
        for sg in SIGMAS:
            d = sel(scenario=sc, sigma=sg, s_true=-1.0, label_noise_C=0.0)
            a.plot(d.S, d.se_slope, ls[sc], color=col[sg], marker="o", label=f"{sc}, scatter σ={sg}")
    a.axhline(0.25, color="k", lw=0.8, ls=":")
    a.text(52, 0.26, "SE = 0.25: just enough to tell 0 from −1 (4 SE apart)", fontsize=8, va="bottom")
    a.set(xscale="log", yscale="log", xlabel="species per family, S", ylabel="standard error of fitted slope",
          title="A. How uncertain is one family's slope?\n(no label noise)")
    a.set_xticks(SIZES); a.set_xticklabels(SIZES)
    a.legend(fontsize=8)

    # B: power to reject slope = 0 when truth is -1
    a = ax[0, 1]
    for sc in SCENARIOS:
        for sg in SIGMAS:
            d = sel(scenario=sc, sigma=sg, s_true=-1.0, label_noise_C=3.0)
            a.plot(d.S, d.reject_slope0, ls[sc], color=col[sg], marker="o", label=f"{sc}, σ={sg}")
    a.axhline(0.8, color="k", lw=0.8, ls=":")
    a.set(xscale="log", ylim=(0, 1.03), xlabel="species per family, S", ylabel="power",
          title="B. Truth is −1: chance we rule out slope 0\n(label noise 3 °C)")
    a.set_xticks(SIZES); a.set_xticklabels(SIZES)
    a.legend(fontsize=8)

    # C: power to reject slope = -1 when truth is 0
    a = ax[0, 2]
    for sc in SCENARIOS:
        for sg in SIGMAS:
            d = sel(scenario=sc, sigma=sg, s_true=0.0, label_noise_C=3.0)
            a.plot(d.S, d.reject_slope_minus1, ls[sc], color=col[sg], marker="o", label=f"{sc}, σ={sg}")
    a.axhline(0.8, color="k", lw=0.8, ls=":")
    a.set(xscale="log", ylim=(0, 1.03), xlabel="species per family, S", ylabel="power",
          title="C. Truth is 0: chance we rule out slope −1\n(label noise 3 °C)")
    a.set_xticks(SIZES); a.set_xticklabels(SIZES)
    a.legend(fontsize=8)

    # D: attenuation
    a = ax[1, 0]
    ncol = {0.0: "#444444", 3.0: "#e6ab02", 6.0: "#e7298a"}
    for sc in SCENARIOS:
        for nz in NOISES:
            d = sel(scenario=sc, sigma=0.1, s_true=-1.0, label_noise_C=nz)
            a.plot(d.S, d.mean_slope, ls[sc], color=ncol[nz], marker="o", label=f"{sc}, label noise {nz:g} °C")
    a.axhline(-1, color="k", lw=0.8, ls=":")
    a.axhline(0, color="k", lw=0.8, ls=":")
    a.set(xscale="log", ylim=(-1.1, 0.05), xlabel="species per family, S", ylabel="average fitted slope",
          title="D. Attenuation: truth is −1, but noisy temperature\nlabels drag the fitted slope toward 0 (σ=0.1)")
    a.set_xticks(SIZES); a.set_xticklabels(SIZES)
    a.legend(fontsize=8)

    # E: false rejection of -1 when truth IS -1
    a = ax[1, 1]
    for sc in SCENARIOS:
        for nz in NOISES:
            d = sel(scenario=sc, sigma=0.1, s_true=-1.0, label_noise_C=nz)
            a.plot(d.S, d.reject_slope_minus1, ls[sc], color=ncol[nz], marker="o", label=f"{sc}, label noise {nz:g} °C")
    a.axhline(0.05, color="k", lw=0.8, ls=":")
    a.text(52, 0.065, "5% = honest false-alarm rate", fontsize=8)
    a.set(xscale="log", ylim=(0, 1.03), xlabel="species per family, S", ylabel="fraction of simulations",
          title="E. Truth is −1: how often we WRONGLY rule out −1\nbecause of label noise (σ=0.1)")
    a.set_xticks(SIZES); a.set_xticklabels(SIZES)
    a.legend(fontsize=8)

    # F: pooled across families
    a = ax[1, 2]
    for sc in SCENARIOS:
        for sg in SIGMAS:
            h = curves[(sc, sg, 3.0)]
            F = pf[(pf.scenario == sc) & np.isclose(pf.sigma, sg) & np.isclose(pf.label_noise_C, 3.0)].F_needed.iloc[0]
            a.plot(Fs, h, ls[sc], color=col[sg], label=f"{sc}, σ={sg}: F = {F:g}")
    a.axhline(TARGET_HALF, color="k", lw=0.8, ls=":")
    a.set(xscale="log", yscale="log", xlim=(3, 400), ylim=(0.03, 2),
          xlabel="number of families, F", ylabel="95% CI half-width of pooled mean slope",
          title=f"F. Pooling families (S={S_FAMILY} each, between-family\nSD of slopes {TAU}, label noise 3 °C); target ±{TARGET_HALF}")
    a.legend(fontsize=8, title="families needed")

    note = "dashed = random sampling of species;  solid = enriched (25% of species ≥50 °C or ≤20 °C).  1000 simulations per point."
    if pilot:
        note += (f"\nReal tpiA pilot (prokaryotes, n={pilot['n']}): scatter of ln C about its fit = "
                 f"{pilot['compliance']['resid_sd']:.3f} (mean compliance), SD of growth temperature = {pilot['sd_T_C']:.1f} °C.")
    fig.suptitle("Power analysis: can we tell slope 0 from slope −1?", fontsize=14, y=0.995)
    fig.text(0.5, 0.005, note, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.045, 1, 0.975))
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    fig.savefig(os.path.join(HERE, "figures", "power.png"), dpi=140)


def main():
    pool = load_temps()
    print(f"prokaryote temperatures: {len(pool)}  range {pool.min():g}-{pool.max():g} C  "
          f"SD {pool.std():.2f} C  frac>=50C {np.mean(pool >= 50):.3f}  frac<=20C {np.mean(pool <= 20):.3f}")
    df = main_grid(pool)
    pf, Fs, curves = pooled(pool)
    pilot = pilot_scatter()
    figure(df, pf, Fs, curves, pilot)

    pd.set_option("display.width", 250, "display.max_rows", 500, "display.max_columns", 30)
    show = ["scenario", "sigma", "label_noise_C", "S", "sd_T_C", "sd_lnT", "mean_slope", "se_slope", "bias",
            "lambda_theory", "reject_slope0", "reject_slope_minus1"]
    print("\n=== truth = -1 ===")
    print(df[df.s_true == -1][show].round(3).to_string(index=False))
    print("\n=== truth = 0 ===")
    print(df[df.s_true == 0][show].round(3).to_string(index=False))
    print("\n=== attenuation (sigma=0.1, S=800) for all slopes ===")
    print(df[(df.sigma == 0.1) & (df.S == 800)][["scenario", "s_true", "label_noise_C", "mean_slope", "bias",
                                                  "lambda_theory", "lambda_empirical"]].round(3).to_string(index=False))
    print("\n=== pooled ===")
    print(pf.round(3).to_string(index=False))
    print("\n=== pilot ===")
    print(pilot)


if __name__ == "__main__":
    main()
