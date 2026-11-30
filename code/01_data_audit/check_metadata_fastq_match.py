from pathlib import Path

metadata_file = "00_metadata/metadata_raw.tsv"
fastq_audit_file = "00_metadata/sample_fastq_audit.tsv"
out_file = "00_metadata/metadata_fastq_match.tsv"

# read metadata IDs
metadata_ids = []
with open(metadata_file) as f:
    header = f.readline().rstrip("\n").split("\t")
    id_col = header.index("ID")
    for line in f:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        metadata_ids.append(parts[id_col])

# read FASTQ audit IDs
fastq_ids = []
fastq_status = {}
with open(fastq_audit_file) as f:
    header = f.readline().rstrip("\n").split("\t")
    id_col = header.index("ID")
    status_col = header.index("pair_status")
    for line in f:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        sid = parts[id_col]
        fastq_ids.append(sid)
        fastq_status[sid] = parts[status_col]

metadata_set = set(metadata_ids)
fastq_set = set(fastq_ids)

with open(out_file, "w") as out:
    out.write("ID\tin_metadata\tin_fastq\tfastq_pair_status\n")
    for sid in sorted(metadata_set | fastq_set, key=lambda x: (not x.isdigit(), x)):
        out.write(
            f"{sid}\t"
            f"{sid in metadata_set}\t"
            f"{sid in fastq_set}\t"
            f"{fastq_status.get(sid, 'NA')}\n"
        )

print("Metadata samples:", len(metadata_ids))
print("FASTQ samples:", len(fastq_ids))
print("Unique metadata IDs:", len(metadata_set))
print("Unique FASTQ IDs:", len(fastq_set))
print("IDs in metadata but not FASTQ:", sorted(metadata_set - fastq_set))
print("IDs in FASTQ but not metadata:", sorted(fastq_set - metadata_set))
print("Output:", out_file)
