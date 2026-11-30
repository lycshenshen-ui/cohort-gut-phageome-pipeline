import re
from pathlib import Path
from collections import defaultdict

fastq_file = "00_metadata/fastq_files.txt"
out_file = "00_metadata/sample_fastq_audit.tsv"
dup_file = "00_metadata/duplicate_fastq_paths.tsv"

records = defaultdict(lambda: {"R1": [], "R2": []})
all_rows = []

with open(fastq_file) as f:
    for line in f:
        path = line.strip()
        if not path:
            continue

        name = Path(path).name

        # Pattern 1: S350_R1.fq.gz / S350_R2.fq.gz
        m1 = re.match(r"^(S[0-9]+)_R([12])\.fq\.gz$", name)

        # Pattern 2: 82.1.fq.gz / 82.2.fq.gz
        m2 = re.match(r"^([0-9]+)\.([12])\.fq\.gz$", name)

        if m1:
            sample_id = m1.group(1)
            read = "R" + m1.group(2)
        elif m2:
            sample_id = m2.group(1)
            read = "R" + m2.group(2)
        else:
            continue

        records[sample_id][read].append(path)
        all_rows.append((sample_id, read, path, name))

if not all_rows:
    raise SystemExit("ERROR: No valid FASTQ files detected.")

# write audit table
with open(out_file, "w") as out:
    out.write("ID\tn_R1\tn_R2\tR1\tR2\tpair_status\n")

    status_counts = defaultdict(int)

    for sample_id in sorted(records.keys(), key=lambda x: (not x.isdigit(), x)):
        r1_paths = sorted(records[sample_id]["R1"])
        r2_paths = sorted(records[sample_id]["R2"])

        n_R1 = len(r1_paths)
        n_R2 = len(r2_paths)

        if n_R1 == 1 and n_R2 == 1:
            status = "paired"
        elif n_R1 == 0 and n_R2 >= 1:
            status = "missing_R1"
        elif n_R1 >= 1 and n_R2 == 0:
            status = "missing_R2"
        elif n_R1 > 1 or n_R2 > 1:
            status = "duplicated_paths"
        else:
            status = "unknown"

        status_counts[status] += 1

        out.write(
            f"{sample_id}\t{n_R1}\t{n_R2}\t"
            f"{';'.join(r1_paths)}\t{';'.join(r2_paths)}\t{status}\n"
        )

# write duplicate details if any
duplicates = []
for sample_id in records:
    for read in ["R1", "R2"]:
        paths = records[sample_id][read]
        if len(paths) > 1:
            for p in paths:
                duplicates.append((sample_id, read, p, Path(p).name))

if duplicates:
    with open(dup_file, "w") as dup:
        dup.write("ID\tread\tpath\tfilename\n")
        for row in duplicates:
            dup.write("\t".join(row) + "\n")
    print("WARNING: duplicated FASTQ paths detected.")
    print("Duplicate details written to:", dup_file)

print("Total FASTQ files:", len(all_rows))
print("Total samples:", len(records))
for status, count in sorted(status_counts.items()):
    print(status, count)
print("Output:", out_file)
