# Submission gates 1 and 2

Put the five files in `gates/` at the top of the repository and run from the repository root.
Both scripts need Python 3.9 or later. Gate 1 needs pandas and openpyxl (already in
`environment.yml`). Gate 2 uses the standard library only. Use the `.docx` manuscript: a PDF
works, but line wrapping makes anchors and reference entries less reliable.

## Gate 1: every number traces to the workbook

    python gates/gate1_check_numbers.py \
        --manuscript manuscript_v2.docx \
        --workbook results/Supplementary_Data_Tables.xlsx \
        --claims gates/claims.json \
        --results-dir results \
        --out gates/out

Pass means all of these hold:

1. Each claim's printed number equals its workbook value rounded half up to the decimals printed.
2. Every number in the manuscript scope is covered by a claim, a declared literal, or a declared
   ignore rule. A number nobody declared fails the gate.
3. No claim is marked `TODO`, and no anchor is missing or ambiguous.
4. Each workbook sheet equals the CSV it was compiled from, and every CSV under `results/` is in
   the workbook.

What it does not show: that the workbook is right. It checks transcription and completeness only.

Start a claims file for a new manuscript version:

    python gates/gate1_check_numbers.py --manuscript manuscript_v2.docx \
        --workbook results/Supplementary_Data_Tables.xlsx --claims gates/claims.json --init

This writes `gates/claims.todo.json` with one entry per uncovered number. Trim each anchor to a
short phrase copied from the manuscript, then give the entry a `value` or a `literal`.

### Claims file

    {
      "scope":  {"stop_at": "regex where the reference list begins"},
      "ignore": [{"pattern": "regex", "reason": "why these digits are not results"}],
      "claims": [
        {"id": "oec_npy_p28", "text": "11.4",
         "anchors": ["11.4% at P28", "42.2% to 11.4%"],
         "value": {"cell": ["postnatal_rewiring_stats", {"cell_type": "OEC", "gene": "Npy"}, "pct_P28"]}},
        {"id": "promoter_window", "text": "2", "anchors": ["TSS +/- 2 kb, percentage"],
         "literal": "promoter window, set in 05_phase2b_metatac_audit.py"}
      ]
    }

- `text` is the number exactly as printed. `25.0` and `25` are different claims.
- Each anchor is a phrase from the manuscript that contains the number once. Every place the
  anchor occurs is checked, so one claim can cover the Abstract, Results and Discussion.
- `nth` (optional) picks which of several equal numbers inside one anchor a claim refers to, counting from 1. Use it for table rows such as `0.0% 0.0% 0.0%`.
- `literal` marks a number that does not come from the workbook (a method parameter). Literals are
  counted and listed so a reviewer can read them. Keep them few.
- Sheet names may be given as the full CSV stem; the 31-character Excel limit is handled.

Value expressions:

| Expression | Meaning |
| --- | --- |
| `{"cell": [sheet, where, column]}` | one cell; `where` must select exactly one row |
| `{"cells": [sheet, where, [columns]]}` | several columns of one row |
| `{"column": [sheet, where, column]}` | one column over all matching rows (`{}` selects all) |
| `{"list": [expr, ...]}` | explicit list of single values |
| `{"min": X}`, `{"max": X}`, `{"sum": X}`, `{"mean": X}` | over a `cells`, `column` or `list` |
| `{"count": [sheet, where]}` | number of matching rows |
| `{"add": [a, b]}`, `{"sub": [a, b]}`, `{"mul": [a, b]}`, `{"div": [a, b]}` | arithmetic on single values |
| `{"wmean": {"values": X, "weights": Y}}` | weighted mean |
| `{"round": [expr, n]}` | round half up to n decimals |

Default ignore rules cover DOIs, URLs, ORCID iDs, accession numbers, age labels such as P4-7,
names such as Progenitor-1, figure and table numbers, and citation years. Everything they skip is
written to `gate1_ignored.csv`.

Outputs in `--out`: `gate1_claims.csv`, `gate1_unmapped.csv`, `gate1_ignored.csv`.
Exit codes: 0 pass, 1 fail, 2 bad input, 3 built-in control failed.

`claims_v3_example.json` is a worked example for manuscript v3. It maps 68 claims and is expected
to fail on v3 with 18 mismatches and many uncovered numbers.

## Gate 2: every DOI and GEO accession resolves

    python gates/gate2_resolve_refs.py \
        --manuscript manuscript_v2.docx \
        --expected gates/datasets_expected.json \
        --also README.md \
        --mailto tk3126@cumc.columbia.edu \
        --cache gates/.cache --out gates/out

Pass means all of these hold:

1. Every reference entry has a DOI that resolves, and the registry's title, first author and year
   are those of the entry. A DOI that is not registered is reported with Crossref's best match.
2. No cited work carries a retraction, withdrawal, correction or expression-of-concern notice at
   Crossref without that showing as a failure to be read.
3. Every in-text citation has a reference entry and every entry is cited.
4. Every other DOI in the manuscript or the `--also` files is registered.
5. Every GEO accession in those files is declared in `datasets_expected.json`; the declared capture
   platform is named in GEO's own record; no other capture platform is named there unless listed
   under `also_present_ok` with a reason; the declared organism is listed; and the declared
   citation is the paper GEO links to the series.

What it does not show: that a cited paper supports the sentence that cites it.

Where GEO's record names no capture platform, add `capture_checked_by_hand` with the source you checked (the paper's Methods). Where GEO links a different version of the paper, such as the preprint, add `citation_checked_by_hand`. Neither note can override a platform that GEO does name.

`datasets_expected.json` is the one place where platform, organism and citation are declared. Build
the README dataset table from it so the two cannot drift apart.

Controls run on every invocation: an offline control with canned registry answers, then an online
control with four questions whose answers are known. `--control-only` runs the offline control
without any network. Exit codes are as for Gate 1.

Requests are paced at two per second and identified by `--mailto`, as Crossref and NCBI ask.
`--cache` keeps answers between runs; delete the folder to force fresh lookups.

A publisher `new_version` entry that names the reference's own DOI is reported as a note, not a failure: it is the same record registered again. Any other notice (correction, concern, retraction, or a new version under another DOI) still fails until it is read.
