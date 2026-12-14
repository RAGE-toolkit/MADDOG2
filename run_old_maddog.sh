#!/usr/bin/env bash
# Run the old (R) MADDOG designation pipeline on a query set.
#
# designation.sh runs from inside the old MADDOG repo and reads a folder
# <RUN_NAME>/ holding one .fasta and one .csv (ID,year,country,assignment).
# This script builds that folder, converts the metadata (TSV, CSV or
# space-separated) to comma-delimited, and answers the interactive prompts:
#   1. "Have you pulled the repository?"      -> Y
#   2. "Name of the folder ..."               -> RUN_NAME
#   3. "Add new lineages to the reference?"   -> NEW_LINEAGES (default N)
#
# Usage
#   bash run_old_maddog.sh QUERY.fa METADATA.tsv RUN_NAME [MADDOG_DIR]
#
# Example
#   bash run_old_maddog.sh test_data/PHL_2026/PHL.fa \
#       test_data/PHL_2026/PHL_metadata.tsv PHL_2026_old
#
# Environment
#   NEW_LINEAGES=Y   answer Y to the last prompt (zips the run, writes NEXT_STEPS.eml)
#   THREADS=8        MAFFT and iqtree threads (designation.sh: MAFFT 1, iqtree -nt 6)

set -euo pipefail

if [[ $# -lt 3 ]]; then
    sed -n '2,20p' "$0"
    exit 1
fi

query=$(realpath "$1")
metadata=$(realpath "$2")
runname=$3
maddog_dir=$(realpath "${4:-$(dirname "$(realpath "$0")")/../MADDOG}")
new_lineages=${NEW_LINEAGES:-N}
threads=${THREADS:-}
[[ -z "$threads" || "$threads" =~ ^[0-9]+$ ]] || { echo "THREADS must be a number" >&2; exit 1; }

[[ -f "$query" ]] || { echo "Query FASTA not found: $query" >&2; exit 1; }
[[ -f "$metadata" ]] || { echo "Metadata not found: $metadata" >&2; exit 1; }
[[ -f "$maddog_dir/designation.sh" ]] || { echo "designation.sh not found in $maddog_dir" >&2; exit 1; }
[[ "$runname" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "RUN_NAME may only use letters, digits, . _ -" >&2; exit 1; }

run_dir="$maddog_dir/$runname"
if [[ -e "$run_dir" ]]; then
    echo "$run_dir already exists; pick another RUN_NAME or remove it" >&2
    exit 1
fi
mkdir -p "$run_dir"

# Sequence names are cut at the first space so they match the metadata IDs
awk '/^>/ {print $1; next} {print}' "$query" > "$run_dir/$runname.fasta"

python3 - "$metadata" "$run_dir/$runname.fasta" "$run_dir/${runname}_metadata.csv" <<'EOF'
import csv
import re
import sys

metadata, fasta, out = sys.argv[1:]
COLUMNS = ["ID", "year", "country", "assignment"]


def split(line):
    if "\t" in line:
        return [f.strip() for f in line.split("\t")]
    if "," in line:
        return next(csv.reader([line]))
    return re.split(r"\s+", line.strip())


with open(metadata, newline="") as handle:
    lines = [l.rstrip("\r\n") for l in handle if l.strip()]
header = split(lines[0])
missing = [c for c in COLUMNS[:3] if c not in header]
if missing:
    sys.exit(f"Metadata is missing column(s): {', '.join(missing)} (found {header})")

rows = []
for line in lines[1:]:
    fields = split(line)
    fields += [""] * (len(header) - len(fields))
    record = dict(zip(header, fields))
    rows.append([record.get(c, "") for c in COLUMNS])

with open(out, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(COLUMNS)
    writer.writerows(rows)

ids = {r[0] for r in rows}
seqs = {l[1:].strip() for l in open(fasta) if l.startswith(">")}
print(f"Metadata: {len(rows)} rows -> {out}")
for label, names in (("sequences without metadata", seqs - ids),
                     ("metadata rows without a sequence", ids - seqs)):
    if names:
        print(f"WARNING: {len(names)} {label}: {', '.join(sorted(names)[:10])}"
              + (" ..." if len(names) > 10 else ""), file=sys.stderr)
EOF

designation="$maddog_dir/designation.sh"
if [[ -n "$threads" ]]; then
    # Run a copy with the MAFFT and iqtree thread counts set (as MADDOG-V2 --threads does);
    # designation.sh itself is left untouched
    designation=$(mktemp "${TMPDIR:-/tmp}/designation.XXXXXX.sh")
    trap 'rm -f "$designation"' EXIT
    sed -E -e "s/(iqtree .*-nt )[0-9]+/\1$threads/" \
           -e "s/^([[:space:]]*)mafft /\1mafft --thread $threads /" \
           "$maddog_dir/designation.sh" > "$designation"
    [[ $(grep -c -- "-nt $threads" "$designation") -eq 1 &&
       $(grep -c -- "mafft --thread $threads " "$designation") -eq $(grep -cE '^[[:space:]]*mafft ' "$maddog_dir/designation.sh") ]] ||
        { echo "Could not set MAFFT/iqtree threads in designation.sh" >&2; exit 1; }
fi

echo "Running old MADDOG designation in $maddog_dir on $runname (MAFFT/iqtree threads: ${threads:-default, as in designation.sh})"
cd "$maddog_dir"
printf 'Y\n%s\n%s\n' "$runname" "$new_lineages" | bash "$designation" 2>&1 | tee "$runname/designation.log"
