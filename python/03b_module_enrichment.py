import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

DATA_DIR = Path(os.environ.get("CMPP_DATA_DIR", "data"))
OUT_DIR = Path(os.environ.get("CMPP_OUT_DIR", "results"))

ELEVATED_CLASSES = {"Tissue enriched", "Group enriched", "Tissue enhanced"}
CELL_ELEVATED = {"Cell type enriched", "Group enriched", "Cell type enhanced"}
BLOOD_ELEVATED = {"Immune cell enriched", "Group enriched", "Immune cell enhanced"}
MIN_BG_COUNT = 3
N_PERM = 5000
N_BMI_BINS = 20
SPECIAL_MAP = {"NTPROBNP": ["NPPB"]}


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def load_hpa(path):
    cols = [
        "Gene", "Gene synonym",
        "RNA tissue specificity", "RNA tissue specific nTPM",
        "RNA single cell type specificity", "RNA single cell type specific nTPM",
        "RNA blood cell specificity", "RNA blood cell specific nTPM",
    ]
    hpa = pd.read_csv(path, sep="\t", dtype=str, usecols=lambda c: c in cols)
    hpa["_has"] = hpa["RNA tissue specificity"].notna()
    hpa = hpa.sort_values("_has", ascending=False).drop_duplicates("Gene").drop(columns="_has")
    return hpa.set_index("Gene")


def map_olink_to_hpa(assays, hpa):
    symbols = set(hpa.index)
    upper = {g.upper(): g for g in symbols}
    syn = {}
    for g, s in hpa["Gene synonym"].dropna().items():
        for alias in s.split(", "):
            syn.setdefault(alias.strip().upper(), set()).add(g)

    def map_one(sym):
        if sym in symbols:
            return sym
        norm = re.sub(r"ORF", "orf", sym).replace("_", "-")
        if norm in symbols:
            return norm
        if norm.upper() in upper:
            return upper[norm.upper()]
        hits = syn.get(sym.upper(), set()) | syn.get(norm.upper(), set())
        return next(iter(hits)) if len(hits) == 1 else None

    mapped = {}
    for sym in assays:
        if sym in SPECIAL_MAP:
            mapped[sym] = SPECIAL_MAP[sym]
            continue
        g = map_one(sym)
        if g:
            mapped[sym] = [g]
            continue
        if "_" in sym:
            parts = [map_one(p) for p in sym.split("_")]
            mapped[sym] = [p for p in parts if p]
        else:
            mapped[sym] = []
    return mapped


def extract_terms(hpa, genes, spec_col, ntpm_col, allowed_classes):
    terms = set()
    for g in genes:
        if g not in hpa.index:
            continue
        row = hpa.loc[g]
        if row[spec_col] in allowed_classes and isinstance(row[ntpm_col], str):
            terms |= {item.split(":")[0].strip() for item in row[ntpm_col].split(";")}
    return terms


def run_module_enrichment(df, term_col, source_name, seed=20261013):
    bg_n = len(df)
    all_terms = sorted({t for s in df[term_col] for t in s})
    bg_sets = {t: np.array([t in s for s in df[term_col]], dtype=bool) for t in all_terms}
    valid_terms = [t for t in all_terms if bg_sets[t].sum() >= MIN_BG_COUNT]

    df = df.copy()
    df["bmi_bin"] = pd.qcut(df["beta_bmi_per_unit"], q=N_BMI_BINS, labels=False, duplicates="drop")
    non_sig = df[df["module"] == 0]
    bin_pools = {b: non_sig.index[non_sig["bmi_bin"] == b].to_numpy() for b in non_sig["bmi_bin"].unique()}

    rng = np.random.default_rng(seed)
    rows = []
    for mod in sorted(m for m in df["module"].unique() if m > 0):
        mod_df = df[df["module"] == mod]
        mod_idx = mod_df.index.to_numpy()
        k_mod = len(mod_idx)
        bin_counts = mod_df["bmi_bin"].value_counts().to_dict()

        # Draw 5,000 BMI-matched control sets from the 2,774 non-signature proteins
        perm_samples = np.empty((N_PERM, k_mod), dtype=int)
        pos = 0
        for b, cnt in bin_counts.items():
            pool = bin_pools[b]
            for r in range(N_PERM):
                perm_samples[r, pos : pos + cnt] = rng.choice(pool, size=cnt, replace=len(pool) < cnt)
            pos += cnt

        for term in valid_terms:
            mask = bg_sets[term]
            bg_hits = int(mask.sum())
            obs_hits = int(mask[mod_idx].sum())
            p_hyper = float(hypergeom.sf(obs_hits - 1, bg_n, bg_hits, k_mod))
            perm_hits = mask[perm_samples].sum(axis=1)
            p_emp = float((1 + np.sum(perm_hits >= obs_hits)) / (N_PERM + 1))

            rows.append({
                "source": source_name,
                "module": int(mod),
                "term": term,
                "obs_hits": obs_hits,
                "module_size": k_mod,
                "bg_hits": bg_hits,
                "bg_total": bg_n,
                "p_hyper": p_hyper,
                "p_bmi_perm": p_emp,
            })

    out = pd.DataFrame(rows)
    if len(out):
        out["q_hyper"] = bh_adjust(out["p_hyper"])
    return out


def main():
    pwas = pd.read_csv(OUT_DIR / "pwas_2920_results.csv")
    mods = pd.read_csv(OUT_DIR / "protein_modules.csv")
    df = pwas.merge(mods, on="protein", how="left")
    df["module"] = df["module"].fillna(0).astype(int)

    hpa = load_hpa(DATA_DIR / "proteinatlas_v25.tsv")
    mapped = map_olink_to_hpa(df["protein"], hpa)
    df["hpa_genes"] = df["protein"].map(mapped)

    df["tissue_terms"] = df["hpa_genes"].map(
        lambda gs: extract_terms(hpa, gs, "RNA tissue specificity", "RNA tissue specific nTPM", ELEVATED_CLASSES)
    )
    df["cell_terms"] = df["hpa_genes"].map(
        lambda gs: extract_terms(hpa, gs, "RNA single cell type specificity", "RNA single cell type specific nTPM", CELL_ELEVATED)
    )
    df["blood_terms"] = df["hpa_genes"].map(
        lambda gs: extract_terms(hpa, gs, "RNA blood cell specificity", "RNA blood cell specific nTPM", BLOOD_ELEVATED)
    )

    results = pd.concat([
        run_module_enrichment(df, "tissue_terms", "HPA_tissue", seed=20261013),
        run_module_enrichment(df, "cell_terms", "HPA_single_cell", seed=20261014),
        run_module_enrichment(df, "blood_terms", "HPA_blood_lineage", seed=20261015),
    ], ignore_index=True)
    results.to_csv(OUT_DIR / "module_hpa_enrichment_bmi_matched.csv", index=False)


if __name__ == "__main__":
    main()
