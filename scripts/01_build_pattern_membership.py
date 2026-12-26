#!/usr/bin/env python3

import csv
from collections import defaultdict
from pathlib import Path

# Portfolio adaptation: paths are supplied by the user.
import argparse

parser = argparse.ArgumentParser(description="Build and check pattern membership")
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--summary", type=Path, required=True)
parser.add_argument("--output-dir", type=Path, required=True)
args = parser.parse_args()
INPUT = args.input
SUMMARY = args.summary
OUTPUT = args.output_dir / "pattern_membership.tsv"
VALIDATION = args.output_dir / "pattern_membership_validation.tsv"

PATTERN_FIELDS = [
    "isolate_origin_flag",
    "amr_contig_consensus_origin",
    "amr_contig_confidence",
    "database_agreement",
    "molecule_type",
    "predicted_mobility",
]


def clean(value):
    return "" if value is None else str(value).strip()


def number(value):
    try:
        return int(float(clean(value)))
    except (TypeError, ValueError):
        return 0


with INPUT.open("r", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    input_columns = reader.fieldnames or []
    rows = list(reader)

if not rows:
    raise SystemExit(f"ERROR: Empty input file: {INPUT}")

required = ["contig_key", "rank", "unique_gene_count", *PATTERN_FIELDS]
missing = [column for column in required if column not in input_columns]

if missing:
    raise SystemExit("ERROR: Missing columns: " + ", ".join(missing))

groups = defaultdict(list)

for row in rows:
    key = tuple(clean(row.get(field)) for field in PATTERN_FIELDS)
    groups[key].append(row)

patterns = []

for key, members in groups.items():
    members.sort(
        key=lambda row: (
            number(row.get("rank")),
            -number(row.get("unique_gene_count")),
        )
    )

    patterns.append(
        {
            "members": members,
            "count": len(members),
            "representative_rank": number(members[0].get("rank")),
            "representative_case": clean(members[0].get("contig_key")),
        }
    )

patterns.sort(
    key=lambda pattern: (
        -pattern["count"],
        pattern["representative_rank"],
    )
)

membership_rows = []
generated_counts = {}

for index, pattern in enumerate(patterns, start=1):
    pattern_id = f"PATTERN_{index:02d}"
    generated_counts[pattern_id] = pattern["count"]

    for member in pattern["members"]:
        membership_rows.append(
            {
                "pattern_id": pattern_id,
                "pattern_contig_count": pattern["count"],
                "representative_case": pattern["representative_case"],
                **{column: clean(member.get(column)) for column in input_columns},
            }
        )

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

output_columns = [
    "pattern_id",
    "pattern_contig_count",
    "representative_case",
    *input_columns,
]

with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=output_columns,
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(membership_rows)

expected_counts = {}

with SUMMARY.open("r", encoding="utf-8", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        expected_counts[clean(row.get("pattern_id"))] = number(
            row.get("pattern_contig_count")
        )

validation_rows = []

for pattern_id in sorted(set(generated_counts) | set(expected_counts)):
    generated = generated_counts.get(pattern_id, 0)
    expected = expected_counts.get(pattern_id, 0)

    validation_rows.append(
        {
            "pattern_id": pattern_id,
            "generated_contig_count": generated,
            "expected_contig_count": expected,
            "status": "MATCH" if generated == expected else "MISMATCH",
        }
    )

with VALIDATION.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "pattern_id",
            "generated_contig_count",
            "expected_contig_count",
            "status",
        ],
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(validation_rows)

mismatches = sum(row["status"] == "MISMATCH" for row in validation_rows)

print(f"Input contigs: {len(rows)}")
print(f"Reconstructed patterns: {len(patterns)}")
print(f"Membership rows: {len(membership_rows)}")
print(f"Validation mismatches: {mismatches}")
print(f"Output: {OUTPUT}")
print(f"Validation: {VALIDATION}")
