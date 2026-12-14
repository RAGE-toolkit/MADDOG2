#!/usr/bin/env python3
"""Find queries that already exist in the sub-clade they were assigned to.

Run this after step 1 (clade assignment) and before step 2 (phylogeny). For each
minor clade the queries landed in, it opens that clade's own reference alignment
and looks for queries that duplicate a reference, by header or by sequence:

  id        the query ID is already a reference ID
  sequence  the query's sequence, ignoring gaps, equals a reference's
  id+sequence   both

Comparison is on **ungapped** sequence on purpose. In the PHL_2026 set all 412
duplicates match a reference exactly once gaps are removed, but only 59 of them
are identical as aligned strings, so a check on aligned text - which is what
IQ-TREE does - misses six out of seven.

Duplicates are written to a table and dropped from the annotation and from the
alignment that step 2 reads, so the tree is built on the remaining queries only.
Their lineages are re-attached afterwards from the reference they matched.

Example
  python -m maddog.scripts.Deduplicate \\
      --annotation RUN/CladeAssignment/clade_annotation.tsv \\
      --input-alignment RUN/CladeAssignment/input_seqs_with_ref_alignment.fa \\
      --outdir RUN/CladeAssignment
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, OrderedDict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))

from maddog.scripts.Phylogeny import find_clade_directory, find_reference_alignment  # noqa: E402

GAP_CHARS = str.maketrans("", "", "-.~? ")


def ungapped(seq):
    return seq.upper().translate(GAP_CHARS)


def read_fasta_allow_duplicates(path):
    """[(id, sequence)] in file order; duplicate IDs are kept, not merged."""
    records, name, chunks = [], None, []

    def flush():
        if name is not None:
            records.append((name, "".join(chunks)))

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                name, chunks = line[1:].split()[0] if line[1:].split() else "", []
            else:
                chunks.append(line.strip())
    flush()
    return records


def read_tsv(path):
    csv.field_size_limit(sys.maxsize)
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames or [], list(reader)


def write_tsv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_fasta(records, path, width=60):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")


def find_duplicates(clade, query_ids, query_seq, registry_dir, aliases):
    """[(query_id, reference_id, match_type)] for queries already in the clade."""
    clade_dir = find_clade_directory(clade, registry_dir, aliases=aliases, strict=False)
    ref_path = find_reference_alignment(clade_dir, clade, ref_alignment=None)
    ref_records = read_fasta_allow_duplicates(ref_path)

    ref_ids = {rid for rid, _ in ref_records}
    by_sequence = {}
    for rid, seq in ref_records:
        by_sequence.setdefault(ungapped(seq), rid)

    hits = []
    for qid in query_ids:
        seq = query_seq.get(qid)
        id_hit = qid if qid in ref_ids else None
        seq_hit = by_sequence.get(ungapped(seq)) if seq is not None else None
        # The ID match is the better answer when both fire: by_sequence keeps one
        # representative per sequence, and this reference set has duplicate
        # sequences of its own, so seq_hit can name a different but identical
        # reference.
        if id_hit:
            hits.append((qid, id_hit, "id+sequence" if seq_hit else "id"))
        elif seq_hit:
            hits.append((qid, seq_hit, "sequence"))
    return hits, clade_dir, ref_path, len(ref_records)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--annotation", required=True, type=Path,
                   help="clade_annotation.tsv from step 1.")
    p.add_argument("--input-alignment", required=True, type=Path,
                   help="input_seqs_with_ref_alignment.fa from step 1.")
    p.add_argument("--outdir", required=True, type=Path,
                   help="Where to write duplicates.tsv and the filtered copies.")
    p.add_argument("--registry-dir", type=Path, default=REPO / "extract_sub_tree/subclades",
                   help="Folder of sub-clade registries.")
    p.add_argument("--clade-column", default="EPA_minor_clade")
    p.add_argument("--sequence-column", default="sequence_id")
    p.add_argument("--clade-dir-alias", nargs="*", default=[],
                   help="CLADE=FOLDER overrides, e.g. SEA4=SEA4-tmp")
    p.add_argument("--report-only", action="store_true",
                   help="Only write duplicates.tsv; do not write the filtered copies.")
    args = p.parse_args()

    aliases = dict(a.split("=", 1) for a in args.clade_dir_alias if "=" in a)
    fields, rows = read_tsv(args.annotation)
    for column in (args.sequence_column, args.clade_column):
        if column not in fields:
            raise SystemExit(f"{args.annotation} has no {column} column; has: {fields}")

    records = read_fasta_allow_duplicates(args.input_alignment)
    counts = Counter(rid for rid, _ in records)
    # a duplicated ID is the reference first, the appended query second
    first_seen, query_seq = set(), {}
    for rid, seq in records:
        if rid in first_seen:
            query_seq[rid] = seq          # later copy is the query
        else:
            first_seen.add(rid)
            query_seq.setdefault(rid, seq)

    groups = OrderedDict()
    for row in rows:
        clade = (row.get(args.clade_column) or "").strip()
        qid = (row.get(args.sequence_column) or "").strip()
        if clade and qid and clade.upper() not in {"NULL", "NA", "NONE", ""}:
            groups.setdefault(clade, []).append(qid)

    all_hits, dropped = [], set()
    for clade, query_ids in groups.items():
        try:
            hits, clade_dir, ref_path, n_ref = find_duplicates(
                clade, query_ids, query_seq, args.registry_dir, aliases)
        except (FileNotFoundError, ValueError) as exc:
            print(f"{clade}: no reference alignment to compare against ({exc}); skipped")
            continue
        kinds = Counter(k for _, _, k in hits)
        print(f"{clade}: {len(query_ids)} queries vs {n_ref} references in {clade_dir.name}"
              f" -> {len(hits)} duplicate(s)"
              + (f"  [{', '.join(f'{k} {v}' for k, v in kinds.items())}]" if hits else ""))
        for qid, rid, kind in hits:
            all_hits.append({"query_id": qid, "reference_id": rid,
                             "match_type": kind, "clade": clade})
            dropped.add(qid)

    dup_path = args.outdir / "duplicates.tsv"
    write_tsv(dup_path, ["query_id", "reference_id", "match_type", "clade"], all_hits)
    print(f"\nwrote {dup_path}  ({len(all_hits)} rows)")

    kept = sum(len(v) for v in groups.values()) - len(dropped)
    print(f"queries kept for the tree: {kept}  (dropped {len(dropped)})")

    if args.report_only:
        print("(--report-only; filtered annotation and alignment not written)")
        return 0

    out_rows = [r for r in rows
                if (r.get(args.sequence_column) or "").strip() not in dropped]
    ann_path = args.outdir / (args.annotation.stem + ".dedup.tsv")
    write_tsv(ann_path, fields, out_rows)

    # keep the first copy of any repeated ID (that is the reference), and drop
    # every record that belongs to a dropped query
    out_records, seen = [], set()
    for rid, seq in records:
        if rid in seen:
            continue                     # later copy of a repeated ID
        if counts[rid] == 1 and rid in dropped:
            continue                     # the query itself
        seen.add(rid)
        out_records.append((rid, seq))
    aln_path = args.outdir / (args.input_alignment.stem + ".dedup.fa")
    write_fasta(out_records, aln_path)

    print(f"wrote {ann_path}  ({len(out_rows)} queries)")
    print(f"wrote {aln_path}  ({len(out_records)} records, from {len(records)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
