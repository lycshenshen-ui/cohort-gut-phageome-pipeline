import os
from pathlib import Path
import csv
import sys

BASE = Path(os.environ["PHAGEOME_PROJECT"])

TABLE = (
    BASE
    / "reports"
    / "full60_conservative_mediumplus"
    / "full60_conservative_mediumplus.tsv"
)

FASTA_BASE = (
    BASE
    / "05_viral_detection_metaspades"
    / "full60"
    / "genomad"
)

OUT_FASTA = (
    BASE
    / "07_votu_metaspades"
    / "full60_conservative"
    / "full60_conservative_mediumplus.fna"
)

MISSING_TSV = (
    BASE
    / "reports"
    / "full60_conservative_mediumplus"
    / "missing_ids.tsv"
)

EXPECTED = 3132


def read_fasta(path):
    records = {}
    seq_id = None
    seq_lines = []

    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")

            if line.startswith(">"):
                if seq_id is not None:
                    if seq_id in records:
                        raise RuntimeError(
                            f"Duplicate FASTA ID in {path}: {seq_id}"
                        )
                    records[seq_id] = seq_lines

                seq_id = line[1:].split()[0]
                seq_lines = []
            else:
                if seq_id is not None:
                    seq_lines.append(line)

        if seq_id is not None:
            if seq_id in records:
                raise RuntimeError(
                    f"Duplicate FASTA ID in {path}: {seq_id}"
                )
            records[seq_id] = seq_lines

    return records


# 读取 conservative table
with open(TABLE) as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    rows = list(reader)

if len(rows) != EXPECTED:
    sys.exit(
        f"ERROR: table has {len(rows)} rows, expected {EXPECTED}"
    )

# 按样本分组
by_sample = {}

for row in rows:
    sample = row["sample"].strip()
    contig_id = row["contig_id"].strip()
    unique_id = row["unique_id"].strip()

    by_sample.setdefault(sample, []).append(
        {
            "contig_id": contig_id,
            "unique_id": unique_id,
        }
    )

missing = []
written_ids = set()

with open(OUT_FASTA, "w") as out:

    for sample in sorted(by_sample):

        fasta = (
            FASTA_BASE
            / sample
            / "contigs_summary"
            / "contigs_virus.fna"
        )

        if not fasta.exists():
            for item in by_sample[sample]:
                missing.append(
                    (sample, item["contig_id"], "FASTA_NOT_FOUND")
                )
            continue

        records = read_fasta(fasta)

        for item in by_sample[sample]:
            contig_id = item["contig_id"]
            unique_id = item["unique_id"]

            if contig_id not in records:
                missing.append(
                    (sample, contig_id, "CONTIG_NOT_FOUND")
                )
                continue

            if unique_id in written_ids:
                sys.exit(
                    f"ERROR: duplicate output ID: {unique_id}"
                )

            out.write(f">{unique_id}\n")
            for seq_line in records[contig_id]:
                out.write(seq_line + "\n")

            written_ids.add(unique_id)

# 输出 missing report
with open(MISSING_TSV, "w") as handle:
    handle.write("sample\tcontig_id\treason\n")
    for sample, contig_id, reason in missing:
        handle.write(f"{sample}\t{contig_id}\t{reason}\n")

print(f"table_rows   = {len(rows)}")
print(f"fasta_written = {len(written_ids)}")
print(f"missing_ids  = {len(missing)}")
print(f"output_fasta = {OUT_FASTA}")

if len(written_ids) != EXPECTED or missing:
    sys.exit("FAIL: extraction incomplete")

print("PASS: 3132 sequences extracted")
