#!/usr/bin/env python3

import os
from pathlib import Path
import csv
import math
import sys
from collections import defaultdict
from scipy.stats import mannwhitneyu, kruskal

PROJECT = Path(os.environ["PHAGEOME_PROJECT"])

MATRIX_DIR = (
    PROJECT
    / "08_abundance_metaspades"
    / "full60_conservative"
    / "matrices_identity"
)

METADATA = PROJECT / "00_metadata/full60_analysis_metadata_with_factors.tsv"

OUT_DIR = PROJECT / "reports/diversity"
ALPHA_OUT = OUT_DIR / "full60_alpha_diversity.tsv"
SUMMARY_OUT = OUT_DIR / "full60_alpha_diversity_summary.tsv"
TEST_OUT = OUT_DIR / "full60_alpha_diversity_tests.tsv"

INPUTS = {
    "id90": {
        "presence": MATRIX_DIR / "id90_presence_breadth75_matrix.tsv",
        "numreads": MATRIX_DIR / "id90_numreads_matrix.tsv",
    },
    "id95": {
        "presence": MATRIX_DIR / "id95_presence_breadth75_matrix.tsv",
        "numreads": MATRIX_DIR / "id95_numreads_matrix.tsv",
    },
}


def read_metadata(path: Path) -> dict[str, dict[str, str]]:
    result = {}

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            sample_id = row["sample_id"].strip()

            if sample_id in result:
                raise ValueError(f"Duplicated sample_id in metadata: {sample_id}")

            result[sample_id] = row

    if len(result) != 60:
        raise ValueError(f"Expected 60 metadata rows, got {len(result)}")

    return result


def read_presence_richness(path: Path) -> tuple[list[str], dict[str, int]]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        if header[0] != "votu_id":
            raise ValueError(f"First column must be votu_id in {path}")

        samples = header[1:]
        richness = {sample: 0 for sample in samples}
        row_count = 0

        for row in reader:
            row_count += 1
            values = row[1:]

            if len(values) != len(samples):
                raise ValueError(f"Column number mismatch in {path}")

            for sample, value in zip(samples, values):
                v = int(value)
                if v not in {0, 1}:
                    raise ValueError(f"Non-binary presence value: {value}")
                richness[sample] += v

    if row_count != 2143:
        raise ValueError(f"Expected 2143 vOTUs in {path}, got {row_count}")

    return samples, richness


def read_numreads_shannon(path: Path) -> tuple[list[str], dict[str, float], dict[str, float]]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        if header[0] != "votu_id":
            raise ValueError(f"First column must be votu_id in {path}")

        samples = header[1:]
        values_by_sample = {sample: [] for sample in samples}
        row_count = 0

        for row in reader:
            row_count += 1
            values = row[1:]

            if len(values) != len(samples):
                raise ValueError(f"Column number mismatch in {path}")

            for sample, value in zip(samples, values):
                count = float(value)
                if count < 0:
                    raise ValueError(f"Negative numreads value: {count}")
                values_by_sample[sample].append(count)

    if row_count != 2143:
        raise ValueError(f"Expected 2143 vOTUs in {path}, got {row_count}")

    total_reads = {}
    shannon = {}

    for sample, values in values_by_sample.items():
        total = sum(values)
        total_reads[sample] = total

        if total <= 0:
            shannon[sample] = 0.0
            continue

        h = 0.0
        for count in values:
            if count <= 0:
                continue
            p = count / total
            h -= p * math.log(p)

        shannon[sample] = h

    return samples, total_reads, shannon


def mean(values):
    return sum(values) / len(values)


def median(values):
    values = sorted(values)
    n = len(values)
    if n % 2 == 1:
        return values[n // 2]
    return (values[n // 2 - 1] + values[n // 2]) / 2


def summarize(alpha_rows):
    summary_rows = []

    for mode in ["id90", "id95"]:
        for metric in ["observed_richness", "shannon_numreads"]:
            for factor in ["salt", "bp", "four_group"]:
                grouped = defaultdict(list)

                for row in alpha_rows:
                    if row["mode"] != mode:
                        continue
                    grouped[row[factor]].append(float(row[metric]))

                for level in sorted(grouped):
                    values = grouped[level]

                    summary_rows.append({
                        "mode": mode,
                        "metric": metric,
                        "factor": factor,
                        "level": level,
                        "n": len(values),
                        "mean": f"{mean(values):.6f}",
                        "median": f"{median(values):.6f}",
                        "min": f"{min(values):.6f}",
                        "max": f"{max(values):.6f}",
                    })

    return summary_rows


def run_tests(alpha_rows):
    test_rows = []

    for mode in ["id90", "id95"]:
        for metric in ["observed_richness", "shannon_numreads"]:

            rows = [row for row in alpha_rows if row["mode"] == mode]

            # salt: HS vs LS
            hs = [float(row[metric]) for row in rows if row["salt"] == "HS"]
            ls = [float(row[metric]) for row in rows if row["salt"] == "LS"]

            stat, p = mannwhitneyu(hs, ls, alternative="two-sided")

            test_rows.append({
                "mode": mode,
                "metric": metric,
                "comparison": "salt_HS_vs_LS",
                "test": "Mann-Whitney U",
                "n1": len(hs),
                "n2": len(ls),
                "statistic": f"{stat:.6f}",
                "p_value": f"{p:.6g}",
            })

            # bp: HT vs NOR
            ht = [float(row[metric]) for row in rows if row["bp"] == "HT"]
            nor = [float(row[metric]) for row in rows if row["bp"] == "NOR"]

            stat, p = mannwhitneyu(ht, nor, alternative="two-sided")

            test_rows.append({
                "mode": mode,
                "metric": metric,
                "comparison": "bp_HT_vs_NOR",
                "test": "Mann-Whitney U",
                "n1": len(ht),
                "n2": len(nor),
                "statistic": f"{stat:.6f}",
                "p_value": f"{p:.6g}",
            })

            # four groups
            group_values = []
            for group in ["HSHT", "HSNOR", "LSHT", "LSNOR"]:
                values = [float(row[metric]) for row in rows if row["four_group"] == group]
                group_values.append(values)

            stat, p = kruskal(*group_values)

            test_rows.append({
                "mode": mode,
                "metric": metric,
                "comparison": "four_group",
                "test": "Kruskal-Wallis",
                "n1": 15,
                "n2": 15,
                "statistic": f"{stat:.6f}",
                "p_value": f"{p:.6g}",
            })

    return test_rows


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    metadata = read_metadata(METADATA)

    alpha_rows = []

    for mode, paths in INPUTS.items():
        presence_samples, richness = read_presence_richness(paths["presence"])
        numread_samples, total_reads, shannon = read_numreads_shannon(paths["numreads"])

        if presence_samples != numread_samples:
            raise ValueError(f"Sample order differs between presence and numreads for {mode}")

        if set(presence_samples) != set(metadata):
            raise ValueError(f"Sample set mismatch for {mode}")

        for sample in presence_samples:
            meta = metadata[sample]

            alpha_rows.append({
                "sample_id": sample,
                "mode": mode,
                "four_group": meta["four_group"],
                "salt": meta["salt"],
                "bp": meta["bp"],
                "group": meta["group"],
                "sex": meta["sex"],
                "age": meta["age"],
                "BMI": meta["BMI"],
                "mBP": meta["mBP"],
                "salt_intake": meta["salt_intake"],
                "observed_richness": richness[sample],
                "total_votu_numreads": f"{total_reads[sample]:.6f}",
                "shannon_numreads": f"{shannon[sample]:.6f}",
            })

    alpha_fields = [
        "sample_id",
        "mode",
        "four_group",
        "salt",
        "bp",
        "group",
        "sex",
        "age",
        "BMI",
        "mBP",
        "salt_intake",
        "observed_richness",
        "total_votu_numreads",
        "shannon_numreads",
    ]

    with ALPHA_OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=alpha_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(alpha_rows)

    summary_rows = summarize(alpha_rows)

    with SUMMARY_OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "mode",
                "metric",
                "factor",
                "level",
                "n",
                "mean",
                "median",
                "min",
                "max",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    test_rows = run_tests(alpha_rows)

    with TEST_OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "mode",
                "metric",
                "comparison",
                "test",
                "n1",
                "n2",
                "statistic",
                "p_value",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(test_rows)

    print(f"alpha rows = {len(alpha_rows)}")
    print(f"summary rows = {len(summary_rows)}")
    print(f"test rows = {len(test_rows)}")
    print(f"alpha = {ALPHA_OUT}")
    print(f"summary = {SUMMARY_OUT}")
    print(f"tests = {TEST_OUT}")
    print("Finished")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
