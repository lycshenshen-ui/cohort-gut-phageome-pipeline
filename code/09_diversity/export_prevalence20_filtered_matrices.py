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

PREV_DIR = MATRIX_DIR / "prevalence_baseline"
OUTDIR = MATRIX_DIR / "filtered_prevalence20"

MODES = {
    "id90": 88,
    "id95": 71,
}

MATRIX_SUFFIXES = {
    "presence": "presence_breadth75_matrix.tsv",
    "numreads": "numreads_matrix.tsv",
    "covbases": "covbases_matrix.tsv",
    "breadth_percent": "breadth_percent_matrix.tsv",
    "meandepth": "meandepth_matrix.tsv",
}


def read_id_list(path: Path) -> list[str]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty ID list: {path}")

    ids = [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]

    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicated vOTU IDs in {path}")

    return ids


def filter_matrix(
    input_path: Path,
    output_path: Path,
    selected_ids: list[str],
    expected_samples: int = 60,
):
    selected_set = set(selected_ids)
    found = {}

    with input_path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        if len(header) != expected_samples + 1:
            raise ValueError(
                f"{input_path}: expected {expected_samples + 1} columns, "
                f"found {len(header)}"
            )

        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(
                    f"{input_path}, line {line_number}: "
                    f"expected {len(header)} columns, found {len(row)}"
                )

            votu_id = row[0]

            if votu_id in selected_set:
                if votu_id in found:
                    raise ValueError(
                        f"{input_path}: duplicated selected vOTU {votu_id}"
                    )

                found[votu_id] = row

    missing = selected_set - set(found)

    if missing:
        raise ValueError(
            f"{input_path}: missing {len(missing)} selected vOTUs"
        )

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)

        for votu_id in selected_ids:
            writer.writerow(found[votu_id])

    return len(found), len(header) - 1


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    qc_rows = []

    for mode, expected_votus in MODES.items():
        id_file = PREV_DIR / f"{mode}_prevalence20_ids.txt"
        selected_ids = read_id_list(id_file)

        if len(selected_ids) != expected_votus:
            raise ValueError(
                f"{mode}: expected {expected_votus} IDs, "
                f"found {len(selected_ids)}"
            )

        for metric, suffix in MATRIX_SUFFIXES.items():
            input_path = MATRIX_DIR / f"{mode}_{suffix}"
            output_path = (
                OUTDIR
                / f"{mode}_prevalence20_{metric}_matrix.tsv"
            )

            n_votus, n_samples = filter_matrix(
                input_path=input_path,
                output_path=output_path,
                selected_ids=selected_ids,
            )

            qc_rows.append(
                [
                    mode,
                    metric,
                    n_votus,
                    n_samples,
                    "PASS",
                ]
            )

            print(
                f"{mode} {metric}: "
                f"{n_votus} vOTUs × {n_samples} samples, PASS"
            )

    qc_file = OUTDIR / "filtered_matrix_qc.tsv"

    with qc_file.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["mode", "metric", "votus", "samples", "status"]
        )
        writer.writerows(qc_rows)

    print(f"Output directory: {OUTDIR}")
    print("Finished")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
