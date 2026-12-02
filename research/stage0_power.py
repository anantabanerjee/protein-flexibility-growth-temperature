"""Stage 0 power estimate for the repeatability project. Simulation only, no data.

Model. Each contrast c (one warm/cool species pair) gives a vector over K = 190
amino-acid pair types: the log-odds that the substitution runs in the "warm"
direction. observed[c, k] = shared[k] + lineage[c, k] + counting noise.
  repeatability (ICC) = var(shared) / (var(shared) + var(lineage))
  counting noise sd  ~ 2 / sqrt(M), M = substitutions of that type in the contrast
Tests.
  repeatability: mean correlation between each contrast and the mean of the others
                 (leave-one-out), against a null made by flipping the sign of whole
                 contrasts at random. One-sided, alpha 0.05.
  symmetry:      correlation between the mean heat vector and the mean cold vector,
                 when the true correlation of the shared parts is rho. Power to get a
                 95% bootstrap interval (over pair types) below 0.
Usage: ../.venv/bin/python stage0_power.py
"""
import numpy as np

K, TOTAL_SD = 190, 0.5
rng = np.random.default_rng(0)


def simulate(n, icc, m, shared=None):
    if shared is None:
        shared = rng.normal(0, TOTAL_SD * np.sqrt(icc), K)
    lineage = rng.normal(0, TOTAL_SD * np.sqrt(1 - icc), (n, K))
    noise = rng.normal(0, 2 / np.sqrt(m), (n, K))
    return shared + lineage + noise


def loo_stat(x):
    tot = x.sum(0)
    return np.mean([np.corrcoef(x[c], (tot - x[c]) / (len(x) - 1))[0, 1] for c in range(len(x))])


def power_repeat(n, icc, m, sims=200, perms=200):
    hits = 0
    for _ in range(sims):
        x = simulate(n, icc, m)
        obs = loo_stat(x)
        null = [loo_stat(x * rng.choice([-1, 1], (n, 1))) for _ in range(perms)]
        hits += (np.sum(np.array(null) >= obs) + 1) / (perms + 1) <= 0.05
    return hits / sims


def power_symmetry(n_heat, n_cold, icc, m, rho, sims=300, boots=300):
    hits = 0
    for _ in range(sims):
        sd = TOTAL_SD * np.sqrt(icc)
        a = rng.normal(0, 1, K)
        b = rho * a + np.sqrt(1 - rho ** 2) * rng.normal(0, 1, K)
        h = simulate(n_heat, icc, m, shared=sd * a).mean(0)
        c = simulate(n_cold, icc, m, shared=sd * b).mean(0)
        idx = rng.integers(0, K, (boots, K))
        r = [np.corrcoef(h[i], c[i])[0, 1] for i in idx]
        hits += np.percentile(r, 97.5) < 0
    return hits / sims


if __name__ == "__main__":
    print("Repeatability: power to detect, by contrasts (rows) and true ICC (columns)")
    for m in (20, 100):
        print(f" substitutions per pair type per contrast M = {m}")
        print("   N   " + "  ".join(f"ICC {i:<5}" for i in (0.0, 0.02, 0.05, 0.10, 0.20)))
        for n in (10, 20, 30, 60):
            print(f"  {n:>3}  " + "  ".join(f"{power_repeat(n, i, m):>9.2f}" for i in (0.0, 0.02, 0.05, 0.10, 0.20)))
    print("\nSymmetry: power to show a negative heat/cold correlation (M = 100)")
    print("  heat cold  ICC   rho=-1.0  rho=-0.5  rho=0 (false positive)")
    for nh, nc in ((20, 20), (30, 20), (30, 60)):
        for icc in (0.05, 0.10, 0.20):
            print(f"  {nh:>4} {nc:>4}  {icc:<4}  " + "  ".join(
                f"{power_symmetry(nh, nc, icc, 100, r):>8.2f}" for r in (-1.0, -0.5, 0.0)))
