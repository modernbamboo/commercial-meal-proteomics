import math
import os
from pathlib import Path

import numpy as np
import pandas as pd

DATA_DIR = Path(os.environ.get("CMPP_DATA_DIR", "data"))
OUT_DIR = Path(os.environ.get("CMPP_OUT_DIR", "results"))

COMPLEMENT = str.maketrans("ACGT", "TGCA")
Z95 = 1.959963984540054


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def two_sided_normal_p(z):
    z = abs(float(z))
    p = math.erfc(z / math.sqrt(2.0))
    if p > 0.0:
        return p
    return 0.0


def align_alleles(ea, oa, alt, ref):
    if (ea, oa) == (alt, ref):
        return 1, "direct"
    if (ea, oa) == (ref, alt):
        return -1, "swapped"
    if len(ea) == len(oa) == len(alt) == len(ref) == 1 and {ea, oa} not in ({"A", "T"}, {"G", "C"}):
        if (ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)) == (alt, ref):
            return 1, "strand_complement"
        if (ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)) == (ref, alt):
            return -1, "strand_complement_swapped"
    return None


def wald_ratio_pair(exp, out_rows):
    if len(out_rows) == 0:
        return {"status": "not_found"}

    compatible = []
    for _, r in out_rows.iterrows():
        al = align_alleles(exp["effect_allele"], exp["other_allele"], r["alt"], r["ref"])
        if al is not None:
            compatible.append((r, al))

    if len(compatible) != 1:
        return {"status": "allele_mismatch" if not compatible else "multiple_records"}

    outcome, (sign, orientation) = compatible[0]
    bx, sx, fx = float(exp["beta"]), float(exp["se"]), float(exp["eaf"])
    by, sy, fy = float(outcome["beta"]), float(outcome["sebeta"]), float(outcome["af_alt"])
    if not all(math.isfinite(v) for v in (bx, sx, fx, by, sy, fy)) or sy <= 0 or bx == 0:
        return {"status": "invalid_stats"}

    palindromic = {exp["effect_allele"], exp["other_allele"]} in ({"A", "T"}, {"G", "C"})
    aligned_fy = fy if sign == 1 else 1.0 - fy
    if palindromic:
        if 0.42 < fx < 0.58 or 0.42 < aligned_fy < 0.58:
            return {"status": "ambiguous_palindrome"}
        if (fx < 0.5 < aligned_fy) or (aligned_fy < 0.5 < fx):
            sign *= -1
            aligned_fy = 1.0 - aligned_fy
            orientation += "_palindrome_flip"

    aligned_by = sign * by
    beta_mr = aligned_by / bx
    se_first = sy / abs(bx)
    se_second = math.sqrt((sy ** 2) / (bx ** 2) + (aligned_by ** 2) * (sx ** 2) / (bx ** 4))

    p_first = two_sided_normal_p(beta_mr / se_first)
    p_second = two_sided_normal_p(beta_mr / se_second)

    return {
        "status": "ok",
        "orientation": orientation,
        "eaf_diff": abs(fx - aligned_fy),
        "beta_mr": beta_mr,
        "se_mr": se_first,
        "or_mr": math.exp(beta_mr),
        "or_low": math.exp(beta_mr - Z95 * se_first),
        "or_high": math.exp(beta_mr + Z95 * se_first),
        "p_mr": p_first,
        "se_mr_second_order": se_second,
        "p_mr_second_order": p_second,
    }


def main():
    instruments = pd.read_csv(DATA_DIR / "ukbppp_cis_pqtl_instruments.csv")
    instruments = instruments[(instruments["p_value"] < 1.7e-11) & (instruments["f_stat"] > 10.0)].copy()

    finngen = pd.read_csv(DATA_DIR / "finngen_r12_extracted_variants.csv")
    outcomes = sorted(finngen["endpoint"].unique())

    records = []
    for _, exp in instruments.iterrows():
        fg_var = finngen[(finngen["chrom"] == exp["chrom"]) & (finngen["pos_hg38"] == exp["pos_hg38"])]
        for ep in outcomes:
            sub = fg_var[fg_var["endpoint"] == ep]
            res = wald_ratio_pair(exp, sub)
            res.update({
                "protein": exp["protein"],
                "rsid": exp["rsid"],
                "chrom": exp["chrom"],
                "pos_hg38": exp["pos_hg38"],
                "endpoint": ep,
            })
            records.append(res)

    df = pd.DataFrame(records)
    ok = df["status"] == "ok"
    df.loc[ok, "q_mr"] = bh_adjust(df.loc[ok, "p_mr"])
    df.loc[ok, "q_mr_second_order"] = bh_adjust(df.loc[ok, "p_mr_second_order"])
    df.to_csv(OUT_DIR / "mr_wald_ratio_results.csv", index=False)


if __name__ == "__main__":
    main()
