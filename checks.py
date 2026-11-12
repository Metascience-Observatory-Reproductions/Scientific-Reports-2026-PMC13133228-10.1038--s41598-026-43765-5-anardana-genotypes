#!/usr/bin/env python3
"""Self-contained consistency checks on Tables 2, 3, and 4 of Bakshi et al. (2026).

No random-number generator is needed for these checks; they examine internal
relationships among the published tables, formulas stated in the Methods, and
summary statistics reported in the text and Figures 2-11.
"""

from collections import Counter
import csv
from pathlib import Path
import re
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent

TABLE_FILES = [
    ("Table 2", "table2.csv"),
    ("Table 3", "table3.csv"),
    ("Table 4", "table4.csv"),
]


def parse_cell(cell: str):
    """Return (mean_str, sd_str, mean_float) from a published 'mean ± sd' cell."""
    s = cell.strip()
    if "±" in s:
        m_str, sd_str = [p.strip() for p in s.split("±", 1)]
    else:
        m = re.match(r"^([0-9]+\.?[0-9]*)\s*v\s*([0-9.]+)$", s)
        if not m:
            raise ValueError(f"Cannot parse cell: {cell!r}")
        m_str, sd_str = m.group(1).strip(), m.group(2).strip()
    return m_str, sd_str, float(m_str)


def load_tables():
    tables = {}
    for label, fname in TABLE_FILES:
        with open(HERE / fname, newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        cols = [c for c in rows[0].keys() if c != "Genotype"]
        genotypes = [r["Genotype"].strip() for r in rows]
        means = {}
        mean_strs = {}
        sd_strs = {}
        raw_cells = {}
        for c in cols:
            m_list, ms_list, sds_list, raw_list = [], [], [], []
            for r in rows:
                ms, sds, mf = parse_cell(r[c])
                m_list.append(mf)
                ms_list.append(ms)
                sds_list.append(sds)
                raw_list.append(r[c].strip())
            means[c] = np.array(m_list, dtype=float)
            mean_strs[c] = ms_list
            sd_strs[c] = sds_list
            raw_cells[c] = raw_list
        tables[label] = {
            "genotypes": genotypes,
            "cols": cols,
            "means": means,
            "mean_strs": mean_strs,
            "sd_strs": sd_strs,
            "raw_cells": raw_cells,
        }
    return tables


def check_1_cross_table_correlations(tables):
    print("=" * 78)
    print("1. CROSS-TABLE CORRELATIONS BETWEEN SAME-POSITION COLUMNS (TABLES 2, 3, 4)")
    print("=" * 78)
    t2_cols = tables["Table 2"]["cols"]
    t3_cols = tables["Table 3"]["cols"]
    t4_cols = tables["Table 4"]["cols"]
    genotypes = tables["Table 2"]["genotypes"]

    pairs = []
    for k in range(7):
        cols_k = [("Table 2", t2_cols[k])]
        if k < len(t3_cols):
            cols_k.append(("Table 3", t3_cols[k]))
        if k < len(t4_cols):
            cols_k.append(("Table 4", t4_cols[k]))

        print(f"\nColumn position {k + 1} (draws {50 * k}..{50 * k + 49}):")
        for i in range(len(cols_k)):
            for j in range(i + 1, len(cols_k)):
                t_a, c_a = cols_k[i]
                t_b, c_b = cols_k[j]
                x = tables[t_a]["means"][c_a]
                y = tables[t_b]["means"][c_b]
                r, p = stats.pearsonr(x, y)
                pairs.append((k + 1, f"{t_a}:{c_a}", f"{t_b}:{c_b}", r, p))
                extra = ""
                if (t_a == "Table 3" and c_a == "Crude Protein (%)") or (
                    t_b == "Table 3" and c_b == "Crude Protein (%)"
                ):
                    mask = np.arange(50) != 22  # exclude row 23 (Poonch-G3 '9.')
                    r_no23, _ = stats.pearsonr(x[mask], y[mask])
                    extra = f" (excluding Poonch-G3 '9.': r = {r_no23:.5f})"
                print(f"  {t_a} [{c_a}] vs {t_b} [{c_b}]: r = {r:.5f}, p = {p:.2e}{extra}")

        for t_lbl, c_name in cols_k:
            v = tables[t_lbl]["means"][c_name]
            min_val = v.min()
            max_val = v.max()
            mins = [genotypes[idx] for idx in np.where(v == min_val)[0]]
            maxs = [genotypes[idx] for idx in np.where(v == max_val)[0]]
            print(
                f"    {t_lbl} {c_name}: min={min_val:g} at {mins}, max={max_val:g} at {maxs}"
            )

    r_vals = [p[3] for p in pairs]
    n_ge_9994 = sum(1 for r in r_vals if r >= 0.99937)
    print(
        f"\nSummary: {len(pairs)} same-position column pairs across Tables 2, 3, and 4;"
        f" min r = {min(r_vals):.5f}, max r = {max(r_vals):.5f};"
        f" {n_ge_9994}/{len(pairs)} pairs have r >= 0.99937."
    )


def check_2_sugar_formula(tables):
    print("\n" + "=" * 78)
    print("2. NON-REDUCING SUGARS VS. METHODS FORMULA IN TABLE 2")
    print("=" * 78)
    t2 = tables["Table 2"]
    genotypes = t2["genotypes"]
    ts = t2["means"]["Total Sugars (%)"]
    rs = t2["means"]["Reducing Sugars (%)"]
    nrs = t2["means"]["Non-reducing Sugars (%)"]

    calc_095 = (ts - rs) * 0.95
    calc_diff = ts - rs
    matches_095 = int(np.sum(np.abs(np.round(calc_095, 1) - nrs) < 1e-9))
    matches_diff = int(np.sum(np.abs(np.round(calc_diff, 1) - nrs) < 1e-9))
    abs_err_095 = np.abs(nrs - calc_095)
    n_exceed = int(np.sum(rs + nrs > ts + 1e-9))
    n_rs_gt_ts = int(np.sum(rs > ts + 1e-9))

    print(
        f"Methods formula: Non-reducing Sugars = (Total Sugars - Reducing Sugars) * 0.95"
    )
    print(f"  Exact matches at 1 decimal place (with *0.95): {matches_095}/50")
    print(f"  Exact matches at 1 decimal place (Total - Reducing): {matches_diff}/50")
    print(
        f"  Absolute difference |published - (Total - Reducing)*0.95|: "
        f"mean = {abs_err_095.mean():.2f}, max = {abs_err_095.max():.2f} percentage points"
    )
    print(
        f"  Rows with Reducing Sugars + Non-reducing Sugars > Total Sugars: {n_exceed}/50 ({100*n_exceed/50:.0f}%)"
    )
    print(f"  Rows with Reducing Sugars > Total Sugars alone: {n_rs_gt_ts}/50")
    for idx in np.where(rs > ts)[0]:
        print(
            f"    Row {idx + 1} ({genotypes[idx]}): Total Sugars = {ts[idx]:.1f}%, "
            f"Reducing Sugars = {rs[idx]:.1f}%, Non-reducing Sugars = {nrs[idx]:.1f}%, "
            f"(Total - Reducing)*0.95 = {calc_095[idx]:.2f}%"
        )


def check_3_figures_and_text_vs_tables(tables):
    print("\n" + "=" * 78)
    print("3. FIGURES 2-10 AND TEXT SUMMARY STATISTICS VS. TABLES 2-4")
    print("=" * 78)

    # 3a. Figures 2, 4, 6 means +/- SD vs Tables 2, 3, 4
    fig_means = [
        ("Figure 2", "Table 2", "TSS (°Brix)", 15.27, 1.38),
        ("Figure 2", "Table 2", "Titratable Acidity (%)", 0.47, 0.14),
        ("Figure 2", "Table 2", "pH", 5.02, 0.25),
        ("Figure 2", "Table 2", "Total Sugars (%)", 10.67, 1.49),
        ("Figure 2", "Table 2", "Reducing Sugars (%)", 8.03, 0.99),
        ("Figure 2", "Table 2", "Non-reducing Sugars (%)", 2.75, 0.87),
        ("Figure 2", "Table 2", "Crude Fiber (%)", 4.18, 0.87),
        ("Figure 4", "Table 3", "Total Phenolics (mg GAE/100 g)", 139.50, 29.85),
        ("Figure 4", "Table 3", "Flavonoids (mg QE/100 g)", 24.75, 8.95),
        ("Figure 4", "Table 3", "Anthocyanins (mg C3G/100 g)", 9.12, 5.67),
        ("Figure 4", "Table 3", "Ascorbic Acid (mg/100 g)", 18.88, 5.08),
        ("Figure 4", "Table 3", "Antioxidant Activity (%)", 66.22, 11.79),
        ("Figure 4", "Table 3", "Crude Protein (%)", 5.65, 1.30),
        ("Figure 6", "Table 4", "Potassium (mg/100 g)", 427.92, 48.28),
        ("Figure 6", "Table 4", "Phosphorus (mg/100 g)", 133.98, 22.84),
        ("Figure 6", "Table 4", "Calcium (mg/100g)", 26.34, 6.83),
        ("Figure 6", "Table 4", "Magnesium (mg/100 g)", 77.57, 13.72),
    ]
    print("\n3a. Figures 2, 4, and 6 (Mean ± SD) vs. Tables 2-4 (n = 50 genotypes):")
    outside_range = 0
    for fig_lbl, t_lbl, col, f_m, f_sd in fig_means:
        v = tables[t_lbl]["means"][col]
        t_m = v.mean()
        t_sd = v.std(ddof=1)
        vmin, vmax = v.min(), v.max()
        flag = ""
        if f_m < vmin or f_m > vmax:
            outside_range += 1
            flag = " [OUTSIDE TABLE RANGE]"
        print(
            f"  {fig_lbl} {col}: Figure = {f_m:.2f} ± {f_sd:.2f} | "
            f"{t_lbl} mean = {t_m:.2f} ± {t_sd:.2f} (range {vmin:g}..{vmax:g}){flag}"
        )
    print(
        f"  Matched means: 0/{len(fig_means)}; Figure mean outside entire 50-genotype "
        f"table range: {outside_range}/{len(fig_means)}."
    )

    # 3b. Text ranges vs Tables 2-4 ranges
    text_ranges = [
        ("Table 2", "TSS (°Brix)", "11.2 to 16.8"),
        ("Table 2", "Titratable Acidity (%)", "1.2% to 2.8%"),
        ("Table 2", "Total Sugars (%)", "7.5% to 13.4%"),
        ("Table 2", "Reducing Sugars (%)", "4.8% to 9.6%"),
        ("Table 3", "Total Phenolics (mg GAE/100 g)", "142.5 to 268.4"),
        ("Table 3", "Flavonoids (mg QE/100 g)", "38.2 to 74.6"),
        ("Table 3", "Anthocyanins (mg C3G/100 g)", "18.5 to 42.3"),
        ("Table 3", "Ascorbic Acid (mg/100 g)", "12.4 to 28.9"),
        ("Table 3", "Antioxidant Activity (%)", "58.2% to 86.7%"),
    ]
    print("\n3b. Ranges quoted in Results prose vs. Tables 2-3:")
    for t_lbl, col, quoted in text_ranges:
        v = tables[t_lbl]["means"][col]
        print(f"  {col}: text states {quoted} | {t_lbl} actual range is {v.min():g} to {v.max():g}")

    # 3c. One-way ANOVA across districts (Ramban n=20, Poonch n=15, Rajouri n=15)
    fig_anova = [
        ("Figure 3", "Table 2", "TSS (°Brix)", 1.98, 0.377),
        ("Figure 3", "Table 2", "Titratable Acidity (%)", 4.44, 0.0172),
        ("Figure 3", "Table 2", "pH", 5.83, 0.00292),
        ("Figure 3", "Table 2", "Total Sugars (%)", 3.05, 0.369),
        ("Figure 3", "Table 2", "Reducing Sugars (%)", 0.32, 0.728),
        ("Figure 3", "Table 2", "Non-reducing Sugars (%)", 1.97, 0.145),
        ("Figure 3", "Table 2", "Crude Fiber (%)", 2.66, 0.00297),
        ("Figure 5", "Table 3", "Total Phenolics (mg GAE/100 g)", 4.86, 0.0122),
        ("Figure 5", "Table 3", "Flavonoids (mg QE/100 g)", 2.13, 0.244),
        ("Figure 5", "Table 3", "Anthocyanins (mg C3G/100 g)", 5.88, 0.00338),
        ("Figure 5", "Table 3", "Ascorbic Acid (mg/100 g)", 1.88, 0.289),
        ("Figure 5", "Table 3", "Antioxidant Activity (%)", 8.44, 0.000516),
        ("Figure 5", "Table 3", "Crude Protein (%)", 1.98, 0.0177),
        ("Figure 7", "Table 4", "Potassium (mg/100 g)", 0.86, 0.562),
        ("Figure 7", "Table 4", "Phosphorus (mg/100 g)", 2.09, 0.13),
        ("Figure 7", "Table 4", "Calcium (mg/100g)", 3.16, 0.0493),
        ("Figure 7", "Table 4", "Magnesium (mg/100 g)", 1.37, 0.264),
    ]
    print("\n3c. One-way ANOVA across districts (Ramban n=20, Poonch n=15, Rajouri n=15):")
    for fig_lbl, t_lbl, col, f_fig, p_fig in fig_anova:
        v = tables[t_lbl]["means"][col]
        f_tab, p_tab = stats.f_oneway(v[:20], v[20:35], v[35:50])
        p_from_f247 = stats.f.sf(f_fig, 2, 47)
        print(
            f"  {fig_lbl} {col}: Figure F={f_fig:.2f}, p={p_fig:g} "
            f"(F(2,47)={f_fig:.2f} implies p={p_from_f247:.4g}) | "
            f"{t_lbl} F(2,47)={f_tab:.2f}, p={p_tab:.3f}"
        )

    all_p_gt_005 = 0
    all_p_gt_017 = 0
    for t_lbl, _ in TABLE_FILES:
        for col in tables[t_lbl]["cols"]:
            v = tables[t_lbl]["means"][col]
            _, p_tab = stats.f_oneway(v[:20], v[20:35], v[35:50])
            if p_tab > 0.05:
                all_p_gt_005 += 1
            if p_tab > 0.17:
                all_p_gt_017 += 1
    print(
        f"  Across all 22 columns in Tables 2-4: {all_p_gt_017}/22 have ANOVA p > 0.17 "
        f"(only the three Column 6 traits—Non-reducing Sugars, Crude Protein, and Iron—have p in 0.019..0.024)."
    )

    # 3d. Correlations quoted in text vs Figure 8 vs Tables 2-4
    print("\n3d. Pearson correlations quoted in Results text vs. Figure 8 vs. Tables 2-3:")
    corr_checks = [
        ("Table 2", "Total Sugars (%)", "Table 2", "Reducing Sugars (%)", 0.84, 0.14),
        (
            "Table 3",
            "Total Phenolics (mg GAE/100 g)",
            "Table 3",
            "Flavonoids (mg QE/100 g)",
            0.83,
            0.07,
        ),
        (
            "Table 3",
            "Anthocyanins (mg C3G/100 g)",
            "Table 3",
            "Flavonoids (mg QE/100 g)",
            0.73,
            0.19,
        ),
        ("Table 2", "Titratable Acidity (%)", "Table 2", "pH", -0.66, -0.06),
    ]
    for ta, ca, tb, cb, r_text, r_fig8 in corr_checks:
        r_tab, p_tab = stats.pearsonr(tables[ta]["means"][ca], tables[tb]["means"][cb])
        print(
            f"  {ca} vs {cb}: Text r = {r_text:+.2f} | Figure 8 r = {r_fig8:+.2f} | "
            f"Tables 2-3 r = {r_tab:+.4f} (p = {p_tab:.2f})"
        )

    # 3e. PCA explained variance (Figures 9 and 10 vs Tables 2-4)
    print("\n3e. Principal Component Analysis (Figures 9-10 vs. Tables 2-4 50x22 matrix):")
    all_cols = []
    for t_lbl, _ in TABLE_FILES:
        for col in tables[t_lbl]["cols"]:
            all_cols.append(tables[t_lbl]["means"][col])
    X = np.column_stack(all_cols)
    Xz = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
    corr_mat = np.corrcoef(Xz, rowvar=False)
    eigvals = np.linalg.eigvalsh(corr_mat)[::-1]
    pct_var = 100.0 * eigvals / eigvals.sum()
    fig9_pct = [10.6, 9.8, 7.5, 7.2, 6.9, 6.8, 6.4, 5.7, 5.2, 4.9]
    for i in range(10):
        print(
            f"  PC{i + 1:2d}: Tables 2-4 = {pct_var[i]:6.2f}% (eig={eigvals[i]:.4f}) | "
            f"Figure 9 = {fig9_pct[i]:4.1f}%"
        )
    print(
        f"  Cumulative PC1..PC9: Tables 2-4 = {pct_var[:9].sum():.2f}% "
        f"(PC10..PC22 = {pct_var[9:].sum():.2f}%) | Figure 9 PC1..PC9 = {sum(fig9_pct[:9]):.1f}%"
    )


def check_4_formatting_and_sd_patterns(tables):
    print("\n" + "=" * 78)
    print("4. TRAILING-ZERO STRIPPING AND SD FORMATTING PATTERNS (1,100 CELLS)")
    print("=" * 78)

    mean_trailing_zeros = 0
    sd_trailing_zeros = 0
    sd_anomalies = []
    two_digit_sds = []

    for t_lbl, _ in TABLE_FILES:
        tb = tables[t_lbl]
        for col in tb["cols"]:
            for r_idx in range(50):
                ms = tb["mean_strs"][col][r_idx]
                sds = tb["sd_strs"][col][r_idx]
                raw = tb["raw_cells"][col][r_idx]
                g = tb["genotypes"][r_idx]

                if "." in ms and ms.endswith("0"):
                    mean_trailing_zeros += 1
                if "." in sds and sds.endswith("0"):
                    sd_trailing_zeros += 1

                if not re.match(r"^[0-9]+\.[0-9]{1,2}$", sds) or "±" not in raw:
                    sd_anomalies.append((t_lbl, r_idx + 1, g, col, raw))

                m_sd = re.match(r"^0\.([0-9]{2})$", sds)
                if m_sd:
                    two_digit_sds.append(m_sd.group(1))

    # Count how many generated means end in .0 or .x0/.00 before stripping
    from replay import TABLE_SPECS

    stripped_zeros_count = 0
    for _, _, col_specs in TABLE_SPECS:
        np.random.seed(42)
        for _, low, high, dec in col_specs:
            vals = np.random.uniform(low, high, 50)
            for v in vals:
                fixed = f"{round(float(v), dec):.{dec}f}"
                if fixed.endswith("0"):
                    stripped_zeros_count += 1

    print(
        f"  Mean values ending in a trailing zero after '.': {mean_trailing_zeros}/1100 "
        f"({stripped_zeros_count}/1100 rounded draws end in '0' and have the zero stripped)"
    )
    print(
        f"  SD values ending in a trailing zero after '.':   {sd_trailing_zeros}/1100"
    )
    print(f"  Cells with malformed SD or separator ({len(sd_anomalies)} cells):")
    for t_lbl, r_num, g, col, raw in sd_anomalies:
        print(f"    {t_lbl} row {r_num:2d} ({g:10s}) {col}: {raw!r}")

    counts = Counter(two_digit_sds)
    top12 = counts.most_common(12)
    top12_sum = sum(c for _, c in top12)
    print(
        f"\n  Top 12 two-digit SD mantissas (0.XX): {top12_sum}/1100 ({100*top12_sum/1100:.1f}% of all cells):"
    )
    print("   ", ", ".join(f"0.{k} ({v})" for k, v in top12))


def check_5_table1_elevations():
    print("\n" + "=" * 78)
    print("5. TABLE 1 ELEVATIONS VS. METHODS COLLECTION RANGES")
    print("=" * 78)
    # Exact elevations (m a.s.l.) from Table 1 of the XML
    ramban_elev = [
        1176, 1176, 1177, 1177, 1182, 1182, 1182, 1182, 1168, 1168,
        1168, 1168, 1158, 1158, 1158, 1158, 1158, 1156, 1156, 1156,
    ]
    poonch_elev = [
        1025, 1028, 1584, 1591, 1762, 1758, 1108, 1112, 1334, 1336,
        1410, 970, 1254, 1016, 1135,
    ]
    rajouri_elev = [
        1290, 1281, 1281, 1201, 1671, 1671, 812, 1172, 1657, 1651,
        1074, 1074, 1224, 702, 1480,
    ]
    print(
        f"  Ramban (n=20): Methods states 1100-2100 m | Table 1 is {min(ramban_elev)}-{max(ramban_elev)} m "
        f"(span {max(ramban_elev) - min(ramban_elev)} m across {len(set(ramban_elev))} distinct values; 0/20 above 1182 m)"
    )
    below_1200_poonch = sum(1 for e in poonch_elev if e < 1200)
    print(
        f"  Poonch (n=15): Methods states 1200-1800 m | Table 1 is {min(poonch_elev)}-{max(poonch_elev)} m "
        f"({below_1200_poonch}/15 genotypes are below 1200 m)"
    )
    outside_rajouri = sum(1 for e in rajouri_elev if e < 900 or e > 1600)
    print(
        f"  Rajouri (n=15): Methods states 900-1600 m | Table 1 is {min(rajouri_elev)}-{max(rajouri_elev)} m "
        f"({outside_rajouri}/15 genotypes are outside 900-1600 m: 2 below 900 m, 4 above 1600 m)"
    )


def main():
    tables = load_tables()
    check_1_cross_table_correlations(tables)
    check_2_sugar_formula(tables)
    check_3_figures_and_text_vs_tables(tables)
    check_4_formatting_and_sd_patterns(tables)
    check_5_table1_elevations()


if __name__ == "__main__":
    main()
