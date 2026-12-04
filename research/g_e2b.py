"""E2b: operating characteristics of the direct-vs-lagged comparison (PLAN_G amendment CANDIDATE).

Not part of the committed plan. Written 2026-12-04 after the calibration smoke test showed that the
lagged-OU half-life (E2) cannot separate adaptation lag from residual phylogenetic inertia
(see G_E2_LITERATURE.md). It reads ONLY the calibration cache (simulated data on the confirmatory
tree; no confirmatory signature) and reports, for the statistic
    D = max loglik(lagged OU, g_ou.profile_many) - max loglik(direct OU, g_ou.direct_profile_many),
its distribution under each no-lag null set, its 95th percentiles, and its power on the lag sets.
The PI decides whether D replaces E2's decision rule before the primary run.

Usage: OPENBLAS_NUM_THREADS=8 VECLIB_MAXIMUM_THREADS=8 ../.venv/bin/python -W ignore g_e2b.py
Output: data/G_e2b_calib.csv
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g_analysis as A  # noqa: E402
import g_ou as O  # noqa: E402

# group order exactly as built in g_analysis.stage_calib (200 data sets each)
GROUPS = ([f"self_{f}" for f in [0.5, 1, 4]] + [f"null_{k}" for k in A.NULL_ALL] +
          [f"pow_{f}" for f in [1, 2, 4]] + ["plac", "placnull_lin_4", "placnull_d"])


def main(m=200):
    df, S, scale, x, cov, labels = A.load("confirmatory")
    z = np.load(os.path.join(A.D, "G_e2cache_calib.npz"))
    Y, X, ll_lag, half_lag = z["Y"], z["X"], z["loglik"], z["half"]
    assert len(Y) == m * len(GROUPS), (len(Y), m * len(GROUPS))
    ll_dir, half_dir, b_dir = O.direct_profile_many(S, Y, X, cov)
    D = ll_lag - ll_dir
    g = np.repeat(GROUPS, m)
    rows = []
    for name in GROUPS:
        k = g == name
        rows.append(dict(group=name, D_mean=D[k].mean(), D_median=np.median(D[k]), D_q95=np.percentile(D[k], 95),
                         share_D_gt_0=(D[k] > 0).mean(), share_D_gt_2=(D[k] > 2).mean(),
                         lag_half_median=np.median(half_lag[k]), direct_half_median=np.median(half_dir[k])))
    out = pd.DataFrame(rows)
    thr = max(out.set_index("group").loc[["null_lin_4", "null_d"], "D_q95"])
    out["power_vs_null_thr"] = [(D[g == n] > thr).mean() for n in GROUPS]
    out.to_csv(os.path.join(A.D, "G_e2b_calib.csv"), index=False, float_format="%.4g")
    print(out.to_string(index=False))
    print(f"threshold = max 95th percentile of D under null sets lin_4 and d: {thr:.3f}")


if __name__ == "__main__":
    main()
