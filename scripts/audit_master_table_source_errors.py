#!/usr/bin/env python3

import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path


# Portfolio adaptation: explicit paths avoid coupling this script to the thesis server.
import argparse

parser = argparse.ArgumentParser(description="Audit a tab-separated annotation table")
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--output-dir", type=Path, required=True)
args = parser.parse_args()
INPUT_FILE = args.input
args.output_dir.mkdir(parents=True, exist_ok=True)
ISSUES_FILE = args.output_dir / "MASTER_TABLE_SOURCE_QC_ISSUES.tsv"
SUMMARY_FILE = args.output_dir / "MASTER_TABLE_SOURCE_QC_SUMMARY.txt"


def clean(value):
    if value is None:
        return ""
    return str(value).strip()


def safe_float(value):
    text = clean(value)

    if not text:
        return None

    normalized = (
        text.replace(",", ".")
        .replace("%", "")
        .strip()
    )

    try:
        return float(normalized)
    except (TypeError, ValueError):
        return None


def safe_int(value):
    number = safe_float(value)

    if number is None:
        return None

    try:
        return int(number)
    except (TypeError, ValueError):
        return None


def normalize_gene_symbol(value):
    text = clean(value)
    text = re.sub(r"\s+", "", text)
    return text.casefold()


def sha256sum(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b"",
        ):
            digest.update(chunk)

    return digest.hexdigest()


def find_column(fieldnames, candidates):
    lookup = {
        clean(name).casefold(): name
        for name in fieldnames
    }

    for candidate in candidates:
        matched = lookup.get(candidate.casefold())

        if matched:
            return matched

    return None


if not INPUT_FILE.exists():
    raise SystemExit(
        f"ERROR: Input file not found:\n{INPUT_FILE}"
    )


with INPUT_FILE.open(
    "r",
    encoding="utf-8-sig",
    newline="",
) as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t",
    )

    rows = list(reader)
    fields = reader.fieldnames or []


barcode_col = find_column(
    fields,
    ["barcode", "sample_id", "isolate_id"],
)

contig_col = find_column(
    fields,
    ["contig_id", "input_sequence_id"],
)

gene_col = find_column(
    fields,
    [
        "gene",
        "gene_symbol",
        "amr_gene",
        "symbol",
    ],
)

coverage_col = find_column(
    fields,
    ["coverage_percentage"],
)

identity_col = find_column(
    fields,
    [
        "sequence_identity",
        "identity_percentage",
        "percent_identity",
    ],
)

start_col = find_column(
    fields,
    ["input_gene_start", "gene_start"],
)

stop_col = find_column(
    fields,
    ["input_gene_stop", "gene_stop"],
)


required_detected = {
    "barcode": barcode_col,
    "contig": contig_col,
    "gene": gene_col,
}

missing_detected = [
    label
    for label, column in required_detected.items()
    if column is None
]

if missing_detected:
    print("ERROR: Could not detect required columns:")
    for label in missing_detected:
        print(f"  - {label}")

    print("\nAvailable columns:")
    for field in fields:
        print(f"  - {field}")

    raise SystemExit(1)


issues = []


def add_issue(
    severity,
    issue_type,
    line_number="",
    barcode="",
    contig_id="",
    gene="",
    field="",
    observed="",
    expected="",
    explanation="",
    recommended_action="",
):
    issues.append({
        "severity": clean(severity),
        "issue_type": clean(issue_type),
        "source_file": INPUT_FILE.name,
        "source_line": clean(line_number),
        "barcode": clean(barcode),
        "contig_id": clean(contig_id),
        "gene": clean(gene),
        "field": clean(field),
        "observed": clean(observed),
        "expected": clean(expected),
        "explanation": clean(explanation),
        "recommended_action": clean(recommended_action),
    })


global_gene_forms = defaultdict(
    lambda: Counter()
)

contig_gene_forms = defaultdict(
    lambda: defaultdict(Counter)
)


for line_number, row in enumerate(
    rows,
    start=2,
):
    barcode = clean(
        row.get(barcode_col)
    )

    contig_id = clean(
        row.get(contig_col)
    )

    gene = clean(
        row.get(gene_col)
    )

    if not barcode:
        add_issue(
            "ERROR",
            "MISSING_CRITICAL_IDENTIFIER",
            line_number,
            barcode,
            contig_id,
            gene,
            barcode_col,
            "",
            "non-empty barcode",
            "The row cannot be assigned to an isolate.",
            "Recover or exclude the row before downstream analysis.",
        )

    if not contig_id:
        add_issue(
            "ERROR",
            "MISSING_CRITICAL_IDENTIFIER",
            line_number,
            barcode,
            contig_id,
            gene,
            contig_col,
            "",
            "non-empty contig ID",
            "The AMR hit cannot be assigned to a contig.",
            "Recover or exclude the row before downstream analysis.",
        )

    if not gene:
        add_issue(
            "ERROR",
            "MISSING_GENE_SYMBOL",
            line_number,
            barcode,
            contig_id,
            gene,
            gene_col,
            "",
            "non-empty gene symbol",
            "The AMR annotation has no usable gene name.",
            "Review the source annotation row.",
        )

    if gene:
        normalized_gene = normalize_gene_symbol(
            gene
        )

        global_gene_forms[
            normalized_gene
        ][gene] += 1

        contig_gene_forms[
            (barcode, contig_id)
        ][normalized_gene][gene] += 1

    if coverage_col:
        coverage_text = clean(
            row.get(coverage_col)
        )

        coverage = safe_float(
            coverage_text
        )

        if coverage_text and coverage is None:
            add_issue(
                "ERROR",
                "NON_NUMERIC_COVERAGE",
                line_number,
                barcode,
                contig_id,
                gene,
                coverage_col,
                coverage_text,
                "numeric value",
                "Coverage cannot be evaluated numerically.",
                "Trace the original annotation output.",
            )

        elif coverage is not None and coverage < 0:
            add_issue(
                "ERROR",
                "NEGATIVE_COVERAGE",
                line_number,
                barcode,
                contig_id,
                gene,
                coverage_col,
                coverage,
                "value >= 0",
                "Negative coverage is not biologically valid.",
                "Review the calculation or source import.",
            )

        elif coverage is not None and coverage > 100:
            add_issue(
                "REVIEW_REQUIRED",
                "COVERAGE_ABOVE_100",
                line_number,
                barcode,
                contig_id,
                gene,
                coverage_col,
                coverage,
                (
                    "<= 100 if this column represents "
                    "alignment coverage"
                ),
                (
                    "The value may reflect a length ratio rather "
                    "than conventional alignment coverage, or a "
                    "calculation/import problem."
                ),
                (
                    "Trace the original definition and formula. "
                    "Do not cap the value manually."
                ),
            )

    if identity_col:
        identity_text = clean(
            row.get(identity_col)
        )

        identity = safe_float(
            identity_text
        )

        if identity_text and identity is None:
            add_issue(
                "ERROR",
                "NON_NUMERIC_SEQUENCE_IDENTITY",
                line_number,
                barcode,
                contig_id,
                gene,
                identity_col,
                identity_text,
                "numeric value",
                "Sequence identity cannot be interpreted.",
                "Review the source annotation row.",
            )

        elif (
            identity is not None
            and not 0 <= identity <= 100
        ):
            add_issue(
                "ERROR",
                "SEQUENCE_IDENTITY_OUT_OF_RANGE",
                line_number,
                barcode,
                contig_id,
                gene,
                identity_col,
                identity,
                "0–100",
                "Percentage identity must be between 0 and 100.",
                "Review the source value and parsing.",
            )

    if start_col and stop_col:
        start_text = clean(
            row.get(start_col)
        )

        stop_text = clean(
            row.get(stop_col)
        )

        start = safe_int(start_text)
        stop = safe_int(stop_text)

        if start_text and start is None:
            add_issue(
                "ERROR",
                "NON_NUMERIC_GENE_COORDINATE",
                line_number,
                barcode,
                contig_id,
                gene,
                start_col,
                start_text,
                "integer coordinate",
                "Gene start is not numeric.",
                "Review coordinate parsing.",
            )

        if stop_text and stop is None:
            add_issue(
                "ERROR",
                "NON_NUMERIC_GENE_COORDINATE",
                line_number,
                barcode,
                contig_id,
                gene,
                stop_col,
                stop_text,
                "integer coordinate",
                "Gene stop is not numeric.",
                "Review coordinate parsing.",
            )

        if (
            start is not None
            and stop is not None
        ):
            if start <= 0 or stop <= 0:
                add_issue(
                    "ERROR",
                    "NON_POSITIVE_GENE_COORDINATE",
                    line_number,
                    barcode,
                    contig_id,
                    gene,
                    f"{start_col}/{stop_col}",
                    f"{start}/{stop}",
                    "positive coordinates",
                    "Gene coordinates should be positive.",
                    "Review source coordinates.",
                )

            if start > stop:
                add_issue(
                    "ERROR",
                    "GENE_START_AFTER_STOP",
                    line_number,
                    barcode,
                    contig_id,
                    gene,
                    f"{start_col}/{stop_col}",
                    f"{start}/{stop}",
                    "start <= stop",
                    "Gene coordinates appear reversed.",
                    "Check strand handling and coordinate import.",
                )


# Global gene-symbol variants
for normalized_gene, forms_counter in sorted(
    global_gene_forms.items()
):
    forms = sorted(
        forms_counter
    )

    if len(forms) <= 1:
        continue

    observed = "; ".join(
        f"{form} [n={forms_counter[form]}]"
        for form in forms
    )

    add_issue(
        "DATA_STANDARDIZATION_ERROR",
        "GLOBAL_GENE_SYMBOL_CASE_VARIANT",
        field=gene_col,
        observed=observed,
        expected="one canonical gene-symbol spelling",
        explanation=(
            "Multiple capitalization/spacing forms represent "
            "the same normalized gene symbol."
        ),
        recommended_action=(
            "Create a gene-symbol normalization map and "
            "regenerate all derived summaries."
        ),
    )


# Gene-symbol variants within the same barcode/contig
for (
    barcode,
    contig_id,
), normalized_groups in sorted(
    contig_gene_forms.items()
):
    for normalized_gene, forms_counter in sorted(
        normalized_groups.items()
    ):
        forms = sorted(
            forms_counter
        )

        if len(forms) <= 1:
            continue

        observed = "; ".join(
            f"{form} [n={forms_counter[form]}]"
            for form in forms
        )

        add_issue(
            "DATA_STANDARDIZATION_ERROR",
            "CONTIG_GENE_SYMBOL_CASE_VARIANT",
            barcode=barcode,
            contig_id=contig_id,
            field=gene_col,
            observed=observed,
            expected="one canonical spelling within a contig",
            explanation=(
                "The same normalized gene symbol appears in "
                "multiple written forms within one AMR contig. "
                "This can inflate unique_gene_count."
            ),
            recommended_action=(
                "Normalize gene symbols before counting unique genes."
            ),
        )


issue_fields = [
    "severity",
    "issue_type",
    "source_file",
    "source_line",
    "barcode",
    "contig_id",
    "gene",
    "field",
    "observed",
    "expected",
    "explanation",
    "recommended_action",
]


with ISSUES_FILE.open(
    "w",
    encoding="utf-8",
    newline="",
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=issue_fields,
        delimiter="\t",
        lineterminator="\n",
    )

    writer.writeheader()
    writer.writerows(issues)


severity_counts = Counter(
    issue["severity"]
    for issue in issues
)

type_counts = Counter(
    issue["issue_type"]
    for issue in issues
)


with SUMMARY_FILE.open(
    "w",
    encoding="utf-8",
) as handle:

    handle.write(
        "PROJECT REZA — MASTER TABLE SOURCE QC SUMMARY\n"
    )

    handle.write("=" * 65 + "\n")

    handle.write(
        f"Input file: {INPUT_FILE}\n"
    )

    handle.write(
        f"Rows checked: {len(rows)}\n"
    )

    handle.write(
        f"Columns detected: {len(fields)}\n"
    )

    handle.write(
        f"Detected gene column: {gene_col}\n"
    )

    handle.write(
        f"Detected coverage column: {coverage_col or 'NOT FOUND'}\n"
    )

    handle.write(
        f"Detected identity column: {identity_col or 'NOT FOUND'}\n"
    )

    handle.write(
        f"Total reported issues: {len(issues)}\n"
    )

    handle.write(
        f"SHA256: {sha256sum(INPUT_FILE)}\n\n"
    )

    handle.write("ISSUES BY SEVERITY\n")

    for severity, count in sorted(
        severity_counts.items()
    ):
        handle.write(
            f"{severity}\t{count}\n"
        )

    handle.write("\nISSUES BY TYPE\n")

    for issue_type, count in sorted(
        type_counts.items(),
        key=lambda item: (-item[1], item[0]),
    ):
        handle.write(
            f"{issue_type}\t{count}\n"
        )

    handle.write(
        f"\nDetailed report: {ISSUES_FILE}\n"
    )


print("MASTER TABLE SOURCE QC")
print(f"Rows checked: {len(rows)}")
print(f"Detected gene column: {gene_col}")
print(f"Total issues: {len(issues)}")

for severity, count in sorted(
    severity_counts.items()
):
    print(f"{severity}: {count}")

print(f"Detailed report: {ISSUES_FILE}")
print(f"Summary: {SUMMARY_FILE}")
