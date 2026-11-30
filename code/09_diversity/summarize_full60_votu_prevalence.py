#!/usr/bin/env python3

import os
from pathlib import Path
import csv
import sys

PROJECT = Path(os.environ["PHAGEOME_PROJECT"])
MATRIX_DIR = (
    PROJECT
    / "08_abundance_metaspades"
    / "full60_conservative"
    / "matrices_identity"
)
OUTDIR = MATRIX_DIR / "prevalence_baseline"

MODES = ["id90", "id95"]

THRESHOLDS = {
    10: 6,
    20: 12,
    30: 18,
    40: 24,
    50: 30,
}


def read_presence_matrix(path: Path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty matrix: {path}")

    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        if len(header) != 61:
            raise ValueError(
                f"{path}: expected 61 columns "
                f"(votu_id + 60 samples), found {len(header)}"
            )

        samples = header[1:]

        if len(samples) != 60:
            raise ValueError(
                f"{path}: expected 60 samples, found {len(samples)}"
            )

        if len(samples) != len(set(samples)):
            raise ValueError(f"{path}: duplicated sample IDs")

        records = []

        for line_number, row in enumerate(reader, start=2):
            if len(row) != 61:
                raise ValueError(
                    f"{path}, line {line_number}: "
                    f"expected 61 columns, found {len(row)}"
                )

            votu_id = row[0]

            try:
                values = [int(x) for x in row[1:]]
            except ValueError as exc:
                raise ValueError(
                    f"{path}, line {line_number}: non-integer value"
                ) from exc

            if any(value not in (0, 1) for value in values):
                raise ValueError(
                    f"{path}, line {line_number}: "
                    "presence matrix contains values other than 0/1"
                )

            present_samples = sum(values)
            prevalence_percent = 100.0 * present_samples / 60.0

            records.append(
                {
                    "votu_id": votu_id,
                    "present_samples": present_samples,
                    "prevalence_percent": prevalence_percent,
                }
            )

    if len(records) != 2143:
        raise ValueError(
            f"{path}: expected 2143 vOTUs, found {len(records)}"
        )

    votu_ids = [record["votu_id"] for record in records]

    if len(votu_ids) != len(set(votu_ids)):
        raise ValueError(f"{path}: duplicated vOTU IDs")

    return samples, records


def write_votu_prevalence(mode: str, records):
    output = OUTDIR / f"{mode}_votu_prevalence.tsv"

    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["votu_id", "present_samples", "prevalence_percent"]
        )

        for record in records:
            writer.writerow(
                [
                    record["votu_id"],
                    record["present_samples"],
                    f'{record["prevalence_percent"]:.2f}',
                ]
            )


def write_count_distribution(mode: str, records):
    counts = {n: 0 for n in range(61)}

    for record in records:
        counts[record["present_samples"]] += 1

    output = OUTDIR / f"{mode}_prevalence_count_distribution.tsv"

    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "present_samples",
                "number_of_votus",
                "percent_of_2143_votus",
            ]
        )

        for present_samples in range(61):
            number_of_votus = counts[present_samples]
            percent = 100.0 * number_of_votus / 2143.0

            writer.writerow(
                [
                    present_samples,
                    number_of_votus,
                    f"{percent:.2f}",
                ]
            )


def calculate_threshold_summary(mode: str, records):
    rows = []

    for threshold_percent, minimum_samples in THRESHOLDS.items():
        retained = sum(
            record["present_samples"] >= minimum_samples
            for record in records
        )

        rows.append(
            {
                "mode": mode,
                "threshold_percent": threshold_percent,
                "minimum_samples": minimum_samples,
                "retained_votus": retained,
                "retained_percent": 100.0 * retained / 2143.0,
            }
        )

    return rows


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    all_threshold_rows = []
    reference_votu_ids = None
    reference_samples = None

    for mode in MODES:
        matrix = (
            MATRIX_DIR
            / f"{mode}_presence_breadth75_matrix.tsv"
        )

        samples, records = read_presence_matrix(matrix)

        record_by_id = {
            record["votu_id"]: record
            for record in records
        }

        if len(record_by_id) != len(records):
            raise ValueError(f"{mode}: duplicated vOTU IDs")

        votu_ids = list(record_by_id.keys())

        if reference_samples is None:
            reference_samples = samples
        elif samples != reference_samples:
            raise ValueError(
                f"{mode}: sample order differs from previous mode"
            )

        if reference_votu_ids is None:
            reference_votu_ids = votu_ids
        else:
            observed_ids = set(votu_ids)
            expected_ids = set(reference_votu_ids)

            missing_ids = expected_ids - observed_ids
            extra_ids = observed_ids - expected_ids

            if missing_ids or extra_ids:
                raise ValueError(
                    f"{mode}: vOTU ID set differs; "
                    f"missing={len(missing_ids)}, "
                    f"extra={len(extra_ids)}"
                )

            records = [
                record_by_id[votu_id]
                for votu_id in reference_votu_ids
            ]

        write_votu_prevalence(mode, records)
        write_count_distribution(mode, records)

        threshold_rows = calculate_threshold_summary(mode, records)
        all_threshold_rows.extend(threshold_rows)

        print(
            f"{mode}: vOTUs={len(records)}, "
            f"samples={len(samples)}, status=PASS"
        )

    summary_file = OUTDIR / "prevalence_threshold_summary.tsv"

    with summary_file.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "mode",
                "threshold_percent",
                "minimum_samples",
                "retained_votus",
                "retained_percent",
            ]
        )

        for row in all_threshold_rows:
            writer.writerow(
                [
                    row["mode"],
                    row["threshold_percent"],
                    row["minimum_samples"],
                    row["retained_votus"],
                    f'{row["retained_percent"]:.2f}',
                ]
            )

    qc_file = OUTDIR / "prevalence_qc.tsv"

    with qc_file.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["modes", "votus", "samples", "status"])
        writer.writerow(["id90,id95", 2143, 60, "PASS"])

    print(f"Output directory: {OUTDIR}")
    print("Finished")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
