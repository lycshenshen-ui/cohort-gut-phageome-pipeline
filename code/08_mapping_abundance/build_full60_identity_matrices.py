#!/usr/bin/env python3

import os
from pathlib import Path
import sys

PROJECT = Path(os.environ["PHAGEOME_PROJECT"])
BASE = PROJECT / "08_abundance_metaspades/full60_conservative"
SAMPLE_FILE = PROJECT / "reports/full60_metaspades_samples.txt"
OUTDIR = BASE / "matrices_identity"

EXPECTED_COLUMNS = [
    "#rname",
    "startpos",
    "endpos",
    "numreads",
    "covbases",
    "coverage",
    "meandepth",
    "meanbaseq",
    "meanmapq",
]

METRICS = {
    "numreads": int,
    "covbases": int,
    "breadth_percent": float,
    "meandepth": float,
    "presence_breadth75": int,
    "presence_breadth75_depth1": int,
}


def read_samples(path: Path) -> list[str]:
    samples = [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]

    if len(samples) != 60:
        raise ValueError(f"Expected 60 samples, found {len(samples)}")

    if len(samples) != len(set(samples)):
        raise ValueError("Duplicated sample IDs found")

    return samples


def read_coverage(path: Path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty coverage file: {path}")

    records = []

    with path.open() as handle:
        header = handle.readline().strip().split()

        if header != EXPECTED_COLUMNS:
            raise ValueError(
                f"Unexpected header in {path}\n"
                f"Observed: {header}\n"
                f"Expected: {EXPECTED_COLUMNS}"
            )

        for line_number, line in enumerate(handle, start=2):
            fields = line.strip().split()

            if len(fields) != 9:
                raise ValueError(
                    f"{path}, line {line_number}: "
                    f"expected 9 fields, found {len(fields)}"
                )

            votu_id = fields[0]
            numreads = int(fields[3])
            covbases = int(fields[4])
            breadth = float(fields[5])
            meandepth = float(fields[6])

            presence_a = int(breadth >= 75.0)
            presence_b = int(breadth >= 75.0 and meandepth >= 1.0)

            records.append(
                {
                    "votu_id": votu_id,
                    "numreads": numreads,
                    "covbases": covbases,
                    "breadth_percent": breadth,
                    "meandepth": meandepth,
                    "presence_breadth75": presence_a,
                    "presence_breadth75_depth1": presence_b,
                }
            )

    if len(records) != 2143:
        raise ValueError(
            f"{path}: expected 2143 vOTUs, found {len(records)}"
        )

    return records


def write_matrix(
    path: Path,
    votu_ids: list[str],
    samples: list[str],
    values: dict[str, list],
):
    with path.open("w") as handle:
        handle.write("votu_id\t" + "\t".join(samples) + "\n")

        for row_index, votu_id in enumerate(votu_ids):
            row = [votu_id]

            for sample in samples:
                value = values[sample][row_index]
                row.append(str(value))

            handle.write("\t".join(row) + "\n")


def build_mode(mode: str, samples: list[str]):
    coverage_dir = BASE / f"coverage_{mode}"

    matrices = {
        metric: {}
        for metric in METRICS
    }

    reference_votu_ids = None
    summary_rows = []

    for sample in samples:
        coverage_file = coverage_dir / f"{sample}.coverage.tsv"
        records = read_coverage(coverage_file)

        record_by_id = {
            record["votu_id"]: record
            for record in records
        }

        if len(record_by_id) != len(records):
            raise ValueError(
                f"Duplicated vOTU IDs in sample {sample}, mode {mode}"
            )

        votu_ids = list(record_by_id.keys())

        if reference_votu_ids is None:
            reference_votu_ids = votu_ids
        else:
            observed_ids = set(votu_ids)
            expected_ids = set(reference_votu_ids)

            missing_ids = expected_ids - observed_ids
            extra_ids = observed_ids - expected_ids

            if missing_ids or extra_ids:
                raise ValueError(
                    f"vOTU ID set differs in sample {sample}, mode {mode}; "
                    f"missing={len(missing_ids)}, extra={len(extra_ids)}"
                )

            records = [
                record_by_id[votu_id]
                for votu_id in reference_votu_ids
            ]

        for metric in METRICS:
            matrices[metric][sample] = [
                record[metric]
                for record in records
            ]

        count_breadth10 = sum(
            record["breadth_percent"] >= 10.0
            for record in records
        )
        count_breadth25 = sum(
            record["breadth_percent"] >= 25.0
            for record in records
        )
        count_breadth50 = sum(
            record["breadth_percent"] >= 50.0
            for record in records
        )
        count_breadth75 = sum(
            record["presence_breadth75"]
            for record in records
        )
        count_breadth75_depth1 = sum(
            record["presence_breadth75_depth1"]
            for record in records
        )

        if count_breadth75_depth1 > count_breadth75:
            raise ValueError(
                f"{mode}, {sample}: B presence exceeds A presence"
            )

        summary_rows.append(
            [
                sample,
                count_breadth10,
                count_breadth25,
                count_breadth50,
                count_breadth75,
                count_breadth75_depth1,
            ]
        )

    for metric in METRICS:
        output = OUTDIR / f"{mode}_{metric}_matrix.tsv"

        write_matrix(
            output,
            reference_votu_ids,
            samples,
            matrices[metric],
        )

    summary_file = OUTDIR / f"{mode}_sample_presence_summary.tsv"

    with summary_file.open("w") as handle:
        handle.write(
            "sample\tbreadth10\tbreadth25\tbreadth50\t"
            "breadth75\tbreadth75_depth1\n"
        )

        for row in summary_rows:
            handle.write("\t".join(map(str, row)) + "\n")

    return len(reference_votu_ids), len(samples)


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    samples = read_samples(SAMPLE_FILE)

    qc_rows = []

    for mode in ["id90", "id95"]:
        n_votus, n_samples = build_mode(mode, samples)

        qc_rows.append(
            [mode, n_votus, n_samples, "PASS"]
        )

        print(
            f"{mode}: vOTUs={n_votus}, "
            f"samples={n_samples}, status=PASS"
        )

    qc_file = OUTDIR / "matrix_build_qc.tsv"

    with qc_file.open("w") as handle:
        handle.write("mode\tvotus\tsamples\tstatus\n")

        for row in qc_rows:
            handle.write("\t".join(map(str, row)) + "\n")

    print(f"Output directory: {OUTDIR}")
    print("Finished")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
