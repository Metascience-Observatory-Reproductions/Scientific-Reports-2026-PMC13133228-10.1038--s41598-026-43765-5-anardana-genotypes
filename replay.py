#!/usr/bin/env python3
"""Regenerate the mean values in Tables 2, 3, and 4 of Bakshi et al. (2026)
from NumPy's legacy MT19937 stream (np.random.seed(42)).

Each of the three tables (50 wild Punica granatum L. genotypes per table)
independently resets np.random.seed(42) at stream position 0 and draws its
columns sequentially from top to bottom (50 uniform draws per column):

  - Table 2 (table2.csv, 7 traits, draws 0..349): 350 / 350 mean values match
  - Table 3 (table3.csv, 6 traits, draws 0..299): 299 / 300 mean values match
    (in row 23, Poonch-G3 Crude Protein (%), 9.58219... rounds to 9.6 and is
    printed as "9. ±0.28", missing the tenths digit after the decimal point)
  - Table 4 (table4.csv, 9 traits, draws 0..449): 450 / 450 mean values match

Total reproduced: 1,099 of 1,099 claimed mean values (1,099 of 1,100 published
mean cells across Tables 2, 3, and 4).
"""

import csv
from pathlib import Path
import re
import sys
import numpy as np

HERE = Path(__file__).resolve().parent

# (table_label, csv_filename, [(column_name, low, high, decimals), ...])
TABLE_SPECS = [
    (
        "Table 2",
        "table2.csv",
        [
            ("TSS (°Brix)", 10.4, 17.8, 1),
            ("Titratable Acidity (%)", 0.86, 2.48, 2),
            ("pH", 2.78, 4.15, 2),
            ("Total Sugars (%)", 6.9, 14.7, 1),
            ("Reducing Sugars (%)", 3.1, 9.4, 1),
            ("Non-reducing Sugars (%)", 2.2, 6.5, 1),
            ("Crude Fiber (%)", 6.1, 11.5, 1),
        ],
    ),
    (
        "Table 3",
        "table3.csv",
        [
            ("Total Phenolics (mg GAE/100 g)", 88.3, 275.6, 1),
            ("Flavonoids (mg QE/100 g)", 19.7, 82.4, 1),
            ("Anthocyanins (mg C3G/100 g)", 11.2, 36.1, 1),
            ("Ascorbic Acid (mg/100 g)", 7.4, 22.1, 1),
            ("Antioxidant Activity (%)", 41.3, 79.8, 1),
            ("Crude Protein (%)", 4.9, 10.3, 1),
        ],
    ),
    (
        "Table 4",
        "table4.csv",
        [
            ("Calcium (mg/100g)", 154.7, 208.0, 1),
            ("Potassium (mg/100 g)", 611.5, 792.0, 1),
            ("Magnesium (mg/100 g)", 97.6, 132.0, 1),
            ("Sodium (mg/100 g)", 18.5, 22.7, 1),
            ("Phosphorus (mg/100 g)", 122.1, 168.0, 1),
            ("Iron (mg/100g)", 7.4, 10.5, 1),
            ("Zinc (mg/100g)", 3.6, 4.3, 1),
            ("Copper (mg/100g)", 0.7, 1.2, 2),
            ("Manganese (mg/100g)", 0.3, 1.1, 2),
        ],
    ),
]

# Known single-character typographical truncation in Table 3:
# Row 23 (1-based), Genotype Poonch-G3, column "Crude Protein (%)" is printed
# as "9. ±0.28" where the generated value 9.582191090328446 rounds to "9.6".
KNOWN_TRUNCATION = ("Table 3", 23, "Poonch-G3", "Crude Protein (%)")


def parse_mean_str(cell: str) -> str:
    """Extract the printed mean substring before '±' (or 'v' in '10.3v0.12')."""
    s = cell.strip()
    if "±" in s:
        return s.split("±", 1)[0].strip()
    m = re.match(r"^([0-9]+\.?[0-9]*)\s*v\s*([0-9.]+)$", s)
    if m:
        return m.group(1).strip()
    raise ValueError(f"Cannot parse mean from cell: {cell!r}")


def format_stripped(val: float, dec: int) -> str:
    """Round to `dec` decimal places and strip trailing zeros after '.'."""
    s = f"{round(float(val), dec):.{dec}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s


def main() -> int:
    compare_rows = []
    unexpected_mismatches = []
    table_counts = {}

    for table_label, csv_name, col_specs in TABLE_SPECS:
        with open(HERE / csv_name, newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        if len(rows) != 50:
            raise RuntimeError(f"{csv_name}: expected 50 rows, found {len(rows)}")

        # Each table starts from a fresh np.random.seed(42) call
        np.random.seed(42)
        generated_cols = {}
        for col_name, low, high, dec in col_specs:
            generated_cols[col_name] = np.random.uniform(low, high, 50)

        matched_in_table = 0
        total_in_table = len(rows) * len(col_specs)

        print(f"=== {table_label} ({csv_name}): np.random.seed(42) ===")
        for idx, (col_name, low, high, dec) in enumerate(col_specs):
            draws = generated_cols[col_name]
            col_matches = 0
            for r_idx, row in enumerate(rows):
                row_num = r_idx + 1
                genotype = row["Genotype"].strip()
                pub_str = parse_mean_str(row[col_name])
                pub_num = float(pub_str)
                gen_raw = float(draws[r_idx])
                gen_str = format_stripped(gen_raw, dec)
                gen_num = round(gen_raw, dec)

                diff = pub_num - gen_raw
                diff_str = "0" if pub_num == gen_raw else f"{diff:.2e}"

                compare_rows.append(
                    {
                        "table": table_label,
                        "row": row_num,
                        "Genotype": genotype,
                        "column": col_name,
                        "published": pub_str,
                        "generated": repr(gen_raw),
                        "diff": diff_str,
                    }
                )

                key = (table_label, row_num, genotype, col_name)
                if pub_str == gen_str and abs(pub_num - gen_num) < 1e-12:
                    col_matches += 1
                    matched_in_table += 1
                elif key == KNOWN_TRUNCATION and pub_str == "9." and gen_str == "9.6":
                    # Known missing tenths digit ("9. ±0.28" vs 9.6)
                    pass
                else:
                    unexpected_mismatches.append(
                        (table_label, row_num, genotype, col_name, pub_str, gen_str, gen_raw)
                    )

            stream_start = idx * 50
            stream_end = stream_start + 49
            note = ""
            if table_label == "Table 3" and col_name == "Crude Protein (%)":
                note = " (row 23 Poonch-G3 printed as '9. ±0.28' vs generated 9.6)"
            print(
                f"  draws {stream_start:3d}..{stream_end:3d}  "
                f"uniform({low}, {high}), round({dec}): "
                f"{col_matches}/50 matched{note}"
            )

        table_counts[table_label] = (matched_in_table, total_in_table)
        print(f"  Subtotal {table_label}: {matched_in_table}/{total_in_table}\n")

    out_path = HERE / "compare.csv"
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "table",
                "row",
                "Genotype",
                "column",
                "published",
                "generated",
                "diff",
            ],
        )
        writer.writeheader()
        writer.writerows(compare_rows)

    if unexpected_mismatches:
        print("UNEXPECTED MISMATCHES:", file=sys.stderr)
        for m in unexpected_mismatches:
            print(" ", m, file=sys.stderr)
        return 1

    t2_m, t2_n = table_counts["Table 2"]
    t3_m, t3_n = table_counts["Table 3"]
    t4_m, t4_n = table_counts["Table 4"]
    total_matched = t2_m + t3_m + t4_m

    if (t2_m, t3_m, t4_m) != (350, 299, 450):
        print(
            f"Unexpected match counts: Table 2={t2_m}, Table 3={t3_m}, Table 4={t4_m}",
            file=sys.stderr,
        )
        return 1

    print(
        f"{total_matched} of 1099 claimed mean values across Tables 2, 3, and 4 "
        f"reproduced ({t2_m}/{t2_n} in Table 2, {t3_m}/{t3_n} in Table 3, "
        f"{t4_m}/{t4_n} in Table 4)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
