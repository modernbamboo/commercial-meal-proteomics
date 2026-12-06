import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import linalg, stats

DATA_DIR = Path(os.environ.get("CMPP_DATA_DIR", "data"))
OUT_DIR = Path(os.environ.get("CMPP_OUT_DIR", "results"))

CENTERS = list(range(42, 69))
RESAMPLE_CENTERS = list(range(44, 67))
RESAMPLE_N = {"Overall": 1448, "Female": 780, "Male": 646}


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    x = p[ok]
    order = np.argsort(x)
    q = x[order] * len(x) / np.arange(1, len(x) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty(len(x))
    res[order] = np.minimum(q, 1.0)
    out[ok] = res
    return out


def ols_qr(y, X, target_col=1):
    ok = np.isfinite(y)
    y = y[ok]
    X = X[ok]
    n = len(y)
    if n < 50:
        return None
    Q, R, piv = linalg.qr(X, mode="economic", pivoting=True, check_finite=False)
    tol = np.finfo(float).eps * max(X.shape) * abs(R[0, 0])
    rank = int(np.sum(np.abs(np.diag(R)) > tol))
    selected = piv[:rank]
    if target_col not in selected:
        return None

    Q = Q[:, :rank]
    R = R[:rank, :rank]
    coef = linalg.solve_triangular(R, Q.T @ y, check_finite=False)
    resid = y - Q @ (Q.T @ y)
    df = n - rank
    rss = float(resid @ resid)
    inv_r = linalg.solve_triangular(R, np.eye(rank), check_finite=False)
    idx = int(np.flatnonzero(selected == target_col)[0])
    se = math.sqrt((rss / df) * float(np.sum(inv_r[idx] ** 2)))
    beta = float(coef[idx])
    chi2 = (beta / se) ** 2
    p = float(stats.chi2.sf(chi2, 1))
    return beta, se, p, n


def run_deswan(dat, cov_mat, cov_names, proteins, widths=(3, 2, 4)):
    ages = dat["age"].round().to_numpy(int)
    Y = dat[proteins].to_numpy(float)
    rows = []
    interactions = []

    for width in widths:
        for stratum in ("Overall", "Female", "Male"):
            pop = np.ones(len(dat), dtype=bool) if stratum == "Overall" else (dat["sex"] == stratum).to_numpy()
            keep_cov = [i for i, c in enumerate(cov_names) if stratum == "Overall" or not c.startswith("sex")]
            C = cov_mat[:, keep_cov]

            for center in CENTERS:
                lo = pop & (ages >= center - width) & (ages < center)
                hi = pop & (ages > center) & (ages <= center + width)
                take = lo | hi
                grp = hi[take].astype(float)
                X = np.column_stack([C[take, 0], grp, C[take, 1:]])
                yy = Y[take]

                for j, pr in enumerate(proteins):
                    fit = ols_qr(yy[:, j], X, target_col=1)
                    if fit is None:
                        continue
                    beta, se, p, n = fit
                    rows.append({
                        "width": width, "stratum": stratum, "center_age": center,
                        "protein": pr, "n": n, "beta": beta, "se": se, "p_value": p,
                    })

                    if width == 3 and stratum == "Overall":
                        male = (dat["sex"] == "Male").to_numpy()[take].astype(float)
                        Xi = np.column_stack([X, grp * male])
                        fi = ols_qr(yy[:, j], Xi, target_col=Xi.shape[1] - 1)
                        if fi is not None:
                            interactions.append({
                                "center_age": center, "protein": pr,
                                "beta_int": fi[0], "se_int": fi[1], "p_int": fi[2],
                            })

    df = pd.DataFrame(rows)
    df["q_value"] = df.groupby(["width", "stratum", "center_age"])["p_value"].transform(bh_adjust)
    df["q_global"] = df.groupby(["width", "stratum"])["p_value"].transform(bh_adjust)

    int_df = pd.DataFrame(interactions)
    if len(int_df):
        int_df["q_int"] = int_df.groupby("center_age")["p_int"].transform(bh_adjust)
    return df, int_df


def run_equal_n_resampling(dat, cov_mat, cov_names, proteins, n_reps=200, width=3, seed=20261015):
    rng = np.random.default_rng(seed)
    ages = dat["age"].round().to_numpy(int)
    Y = dat[proteins].to_numpy(float)
    out = []

    for stratum, n_per_grp in RESAMPLE_N.items():
        pop = np.ones(len(dat), dtype=bool) if stratum == "Overall" else (dat["sex"] == stratum).to_numpy()
        keep_cov = [i for i, c in enumerate(cov_names) if stratum == "Overall" or not c.startswith("sex")]
        C = cov_mat[:, keep_cov]

        for center in RESAMPLE_CENTERS:
            lo_idx = np.flatnonzero(pop & (ages >= center - width) & (ages < center))
            hi_idx = np.flatnonzero(pop & (ages > center) & (ages <= center + width))
            if len(lo_idx) < n_per_grp or len(hi_idx) < n_per_grp:
                continue

            counts = np.empty(n_reps, dtype=int)
            for rep in range(n_reps):
                s_lo = rng.choice(lo_idx, size=n_per_grp, replace=False)
                s_hi = rng.choice(hi_idx, size=n_per_grp, replace=False)
                take = np.concatenate([s_lo, s_hi])
                grp = np.concatenate([np.zeros(n_per_grp), np.ones(n_per_grp)])
                X = np.column_stack([C[take, 0], grp, C[take, 1:]])
                pvals = np.array([
                    (ols_qr(Y[take, j], X, target_col=1) or (0, 0, 1.0, 0))[2]
                    for j in range(len(proteins))
                ])
                counts[rep] = int(np.sum(bh_adjust(pvals) < 0.05))

            out.append({
                "stratum": stratum,
                "center_age": center,
                "n_per_group": n_per_grp,
                "mean_sig": float(counts.mean()),
                "sd_sig": float(counts.std(ddof=1)),
                "median_sig": float(np.median(counts)),
                "iqr_low": float(np.percentile(counts, 25)),
                "iqr_high": float(np.percentile(counts, 75)),
            })
    return pd.DataFrame(out)


def main():
    dat = pd.read_csv(OUT_DIR / "proteomic_cohort_deswan_input.csv")
    sig = pd.read_csv(OUT_DIR / "pwas_2920_results.csv")
    proteins = sorted(sig.loc[sig["q_value"] < 0.05, "protein"].tolist())

    cov_df = pd.get_dummies(
        dat[["sex", "bmi", "ethnicity", "townsend", "education",
             "smoking", "alcohol", "moderate_activity_days",
             "vigorous_activity_days", "sleep_hours"]],
        drop_first=True, dtype=float
    )
    cov_df.insert(0, "intercept", 1.0)
    cov_mat = cov_df.to_numpy(float)
    cov_names = list(cov_df.columns)

    res_df, int_df = run_deswan(dat, cov_mat, cov_names, proteins)
    res_df.to_csv(OUT_DIR / "deswan_all_widths_strata.csv", index=False)
    int_df.to_csv(OUT_DIR / "deswan_age_sex_interaction.csv", index=False)

    resamp_df = run_equal_n_resampling(dat, cov_mat, cov_names, proteins, n_reps=200)
    resamp_df.to_csv(OUT_DIR / "deswan_equal_n_resampling.csv", index=False)


if __name__ == "__main__":
    main()
