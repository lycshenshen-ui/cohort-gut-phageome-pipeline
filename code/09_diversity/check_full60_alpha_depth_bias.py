#!/usr/bin/env python3

import os
from pathlib import Path
import csv
import math
import sys
from collections import defaultdict

PROJECT = Path(os.environ["PHAGEOME_PROJECT"])

MATRIX_DIR = (
    PROJECT
    / "08_abundance_metaspades"
    / "full60_conservative"
    / "matrices_identity"
)

BASELINE = MATRIX_DIR / "full60_sample_baseline_with_metadata.tsv"
METADATA = PROJECT / "00_metadata/full60_analysis_metadata_with_factors.tsv"

OUT_DIR = PROJECT / "reports/diversity"
OUT = OUT_DIR / "full60_alpha_depth_diagnostic.tsv"
SUMMARY = OUT_DIR / "full60_alpha_depth_diagnostic_summary.tsv"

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


def read_table_by_key(path: Path, key: str) -> dict[str, dict[str, str]]:
    result = {}

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_id = row[key].strip()

            if sample_id in result:
                raise ValueError(f"Duplicated key {sample_id} in {path}")

            result[sample_id] = row

    return result


def read_presence_matrix(path: Path) -> tuple[list[str], dict[str, int]]:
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
                raise ValueError(f"Column mismatch in {path}")

            for sample, value in zip(samples, values):
                v = int(value)

                if v not in {0, 1}:
                    raise ValueError(
                        f"Non-binary value in presence matrix: {value}"
                    )

                richness[sample] += v

    if row_count != 2143:
        raise ValueError(f"Expected 2143 vOTUs in {path}, got {row_count}")

    return samples, richness


def read_numreads_matrix(path: Path) -> tuple[list[str], dict[str, float], dict[str, float]]:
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
                raise ValueError(f"Column mismatch in {path}")

            for sample, value in zip(samples, values):
                count = float(value)

                if count < 0:
                    raise ValueError(f"Negative numreads value: {count}")

                values_by_sample[sample].append(count)

    if row_count != 2143:
        raise ValueError(f"Expected 2143 vOTUs in {path}, got {row_count}")

    total_numreads = {}
    shannon = {}

    for sample, values in values_by_sample.items():
        total = sum(values)
        total_numreads[sample] = total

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

    return samples, total_numreads, shannon


def rank(values: list[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda x: x[1])
    ranks = [0.0] * len(values)

    i = 0

    while i < len(indexed):
        j = i

        while j + 1 < len(indexed) and indexed[j + 1][1] == indexed[i][1]:
            j += 1

        average_rank = (i + 1 + j + 1) / 2.0

        for k in range(i, j + 1):
            original_index = indexed[k][0]
            ranks[original_index] = average_rank

        i = j + 1

    return ranks


def pearson(x: list[float], y: list[float]) -> float:
    if len(x) != len(y):
        raise ValueError("Length mismatch for Pearson correlation")

    n = len(x)

    if n < 2:
        raise ValueError("Need at least two values")

    mean_x = sum(x) / n
    mean_y = sum(y) / n

    num = sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y))
    den_x = math.sqrt(sum((a - mean_x) ** 2 for a in x))
    den_y = math.sqrt(sum((b - mean_y) ** 2 for b in y))

    if den_x == 0 or den_y == 0:
        return float("nan")

    return num / (den_x * den_y)


def spearman(x: list[float], y: list[float]) -> float:
    return pearson(rank(x), rank(y))


def classify_rho(rho: float) -> str:
    if math.isnan(rho):
        return "NA"
    if abs(rho) >= 0.7:
        return "strong"
    if abs(rho) >= 0.5:
        return "moderate_to_strong"
    if abs(rho) >= 0.3:
        return "moderate"
    return "weak"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    metadata = read_table_by_key(METADATA, "sample_id")
    baseline = read_table_by_key(BASELINE, "sample_id")

    if len(metadata) != 60:
        raise ValueError(f"Expected 60 metadata rows, got {len(metadata)}")

    if len(baseline) != 60:
        raise ValueError(f"Expected 60 baseline rows, got {len(baseline)}")

    output_rows = []
    summary_rows = []

    for mode, paths in INPUTS.items():
        presence_samples, richness = read_presence_matrix(paths["presence"])
        numread_samples, total_votu_numreads, shannon = read_numreads_matrix(paths["numreads"])

        if presence_samples != numread_samples:
            raise ValueError(f"Sample order differs between presence and numreads for {mode}")

        if set(presence_samples) != set(metadata):
            raise ValueError(f"Sample set mismatch between {mode} matrix and metadata")

        samples = presence_samples

        for sample in samples:
            meta = metadata[sample]
            base = baseline[sample]

            output_rows.append({
                "sample_id": sample,
                "mode": mode,
                "four_group": meta["four_group"],
                "salt": meta["salt"],
                "bp": meta["bp"],
                "raw_alignments": base["raw_alignments"],
                "id90_retained_percent": base["id90_retained_percent"],
                "id95_retained_percent": base["id95_retained_percent"],
                "observed_richness": richness[sample],
                "total_votu_numreads": f"{total_votu_numreads[sample]:.6f}",
                "shannon_numreads": f"{shannon[sample]:.6f}",
            })

        raw_values = [float(baseline[s]["raw_alignments"]) for s in samples]
        richness_values = [float(richness[s]) for s in samples]
        shannon_values = [float(shannon[s]) for s in samples]
        total_numread_values = [float(total_votu_numreads[s]) for s in samples]

        tests = [
            ("observed_richness", "raw_alignments", richness_values, raw_values),
            ("shannon_numreads", "raw_alignments", shannon_values, raw_values),
            ("observed_richness", "total_votu_numreads", richness_values, total_numread_values),
            ("shannon_numreads", "total_votu_numreads", shannon_values, total_numread_values),
        ]

        for alpha_metric, depth_metric, x, y in tests:
            rho = spearman(x, y)
            summary_rows.append({
                "mode": mode,
                "alpha_metric": alpha_metric,
                "depth_metric": depth_metric,
                "n": len(samples),
                "spearman_rho": f"{rho:.6f}",
                "strength": classify_rho(rho),
            })

    with OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample_id",
                "mode",
                "four_group",
                "salt",
                "bp",
                "raw_alignments",
                "id90_retained_percent",
                "id95_retained_percent",
                "observed_richness",
                "total_votu_numreads",
                "shannon_numreads",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(output_rows)

    with SUMMARY.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "mode",
                "alpha_metric",
                "depth_metric",
                "n",
                "spearman_rho",
                "strength",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"alpha-depth rows = {len(output_rows)}")
    print(f"summary rows = {len(summary_rows)}")
    print(f"output = {OUT}")
    print(f"summary = {SUMMARY}")
    print("Finished")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
