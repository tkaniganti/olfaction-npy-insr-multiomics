#!/usr/bin/env python3
"""Gate 1: every number in the manuscript must trace to the compiled workbook.

The gate passes only when all four hold:
  1. every claim's printed number equals its workbook value, rounded to the
     decimals printed (round half up);
  2. every numeric token in the manuscript scope is consumed by a claim, a
     declared literal, or a declared ignore rule (completeness);
  3. no claim is still marked TODO and no anchor is missing or ambiguous;
  4. (with --results-dir) every workbook sheet equals the CSV it was built from.

A built-in control with known answers, including zero-value cases, runs before
every real check. If the control fails the gate exits 3 and checks nothing.

Usage
  python gate1_check_numbers.py --manuscript ms.docx --workbook results/Supplementary_Data_Tables.xlsx \
         --claims gates/claims.json [--results-dir results] [--out gates/out]
  python gate1_check_numbers.py --manuscript ms.docx --workbook wb.xlsx --claims gates/claims.json --init
        (writes claims.todo.json listing every number that no claim covers yet)

Exit codes: 0 pass, 1 gate failed, 2 bad input, 3 built-in control failed.
"""

import argparse
import csv
import json
import re
import sys
import tempfile
import zipfile
from dataclasses import dataclass, field
from decimal import ROUND_HALF_UP, Decimal, InvalidOperation, getcontext
from pathlib import Path

import pandas as pd

from gate_common import normalise, read_docx, read_manuscript

getcontext().prec = 40

# --------------------------------------------------------------------------- tokens

SCI_RE = re.compile(
    r"(?<![\w.])(?P<m>\d+(?:\.\d+)?) ?x ?10 ?\^? ?(?:\((?P<e>-? ?\d+)\)|(?P<e3>-? ?\d+)(?!\w))"
    r"|(?<![\w.])(?P<m2>\d+(?:\.\d+)?)[eE](?P<e2>[-+]?\d+)(?!\w)"
)
PLAIN_RE = re.compile(
    r"(?<![\w.])(?:(?<=[\s(\[=<>~])[+-])?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?!\w)"
)

# Default ignore rules: identifiers that contain digits but are not results.
# A named group "num" narrows the masked span to that group.
DEFAULT_IGNORES = [
    ("doi", r"\b10\.\d{4,9}/[^\s]+"),
    ("url", r"https?://\S+"),
    ("orcid", r"\b\d{4}-\d{4}-\d{4}-\d{3}[\dX]\b"),
    ("accession", r"\b(?:GSE|GSM|GPL|PRJNA|SRP|SRR|PMC)\d+\b|\bPMID:? ?\d+"),
    ("age_label", r"\bP\d+(?:-\d+)?\b"),
    ("word_hyphen_number", r"\b[A-Za-z][A-Za-z]*-\d+\b(?![.,]\d)"),
    ("figure_table_ref",
     r"\b(?:Figures?|Figs?\.?|Tables?|Supplementary (?:Tables?|Figures?|Data))\s+S?\d+[A-Za-z]?"
     r"(?:\s?-\s?[A-Za-z]?\d*[A-Za-z]?)?"),
    ("citation_year",
     r"(?:et al\.?,?|\b[A-Z][A-Za-z'\-]+(?: and [A-Z][A-Za-z'\-]+)?,?) \(?(?P<num>(?:19|20)\d{2})[a-z]?\b"),
]


@dataclass
class Token:
    start: int
    end: int
    raw: str
    kind: str                 # "plain" or "sci"
    value: Decimal            # plain: the number; sci: the mantissa
    decimals: int
    exponent: int = 0
    ignored_by: str = ""
    claim_id: str = ""

    def key(self):
        return (self.kind, self.value, self.decimals, self.exponent)

    def shown(self):
        return self.raw


def tokenise(text: str):
    tokens, taken = [], []
    for m in SCI_RE.finditer(text):
        mant = m.group("m") or m.group("m2")
        exp = (m.group("e") or m.group("e3") or m.group("e2")).replace(" ", "")
        dec = len(mant.split(".")[1]) if "." in mant else 0
        tokens.append(Token(m.start(), m.end(), m.group(0), "sci", Decimal(mant), dec, int(exp)))
        taken.append((m.start(), m.end()))
    for m in PLAIN_RE.finditer(text):
        if any(s < m.end() and m.start() < e for s, e in taken):
            continue
        raw = m.group(0)
        num = raw.replace(",", "")
        dec = len(num.split(".")[1]) if "." in num else 0
        tokens.append(Token(m.start(), m.end(), raw, "plain", Decimal(num), dec))
    tokens.sort(key=lambda t: t.start)
    return tokens


def parse_claim_text(s: str) -> Token:
    toks = tokenise(normalise(str(s)))
    if len(toks) != 1:
        raise ValueError(f"claim text {s!r} must hold exactly one number")
    return toks[0]


def apply_ignores(text, tokens, rules):
    mask = [""] * len(text)
    for name, pattern in rules:
        for m in re.finditer(pattern, text):
            s, e = (m.span("num") if "num" in m.groupdict() and m.group("num") else m.span())
            for i in range(s, e):
                if not mask[i]:
                    mask[i] = name
    for t in tokens:
        hit = next((mask[i] for i in range(t.start, t.end) if mask[i]), "")
        t.ignored_by = hit


# --------------------------------------------------------------------------- workbook values

def to_decimal(x) -> Decimal:
    if x is None or (isinstance(x, float) and pd.isna(x)):
        raise ValueError("cell is empty")
    if isinstance(x, bool):
        raise ValueError("cell is boolean")
    try:
        if hasattr(x, "item"):
            x = x.item()
        return Decimal(str(x))
    except InvalidOperation:
        raise ValueError(f"cell {x!r} is not numeric")


class Workbook:
    def __init__(self, sheets: dict):
        self.sheets = sheets

    @classmethod
    def load(cls, path):
        return cls(pd.read_excel(path, sheet_name=None))

    def sheet(self, name):
        if name in self.sheets:
            return self.sheets[name]
        short = name[:31]                      # Excel truncates sheet names to 31 characters
        if short in self.sheets:
            return self.sheets[short]
        raise KeyError(f"no sheet {name!r} (have: {', '.join(self.sheets)})")

    def rows(self, sheet, where):
        df = self.sheet(sheet)
        sel = pd.Series(True, index=df.index)
        for col, val in (where or {}).items():
            if col not in df.columns:
                raise KeyError(f"sheet {sheet!r} has no column {col!r}")
            sel &= df[col].astype(str).str.strip() == str(val)
        return df[sel]

    def cell(self, sheet, where, column):
        rows = self.rows(sheet, where)
        if len(rows) != 1:
            raise ValueError(f"{sheet}{where}: expected 1 row, found {len(rows)}")
        if column not in rows.columns:
            raise KeyError(f"sheet {sheet!r} has no column {column!r}")
        return to_decimal(rows.iloc[0][column])


def evaluate(expr, wb: Workbook):
    """Value of a claim expression: a Decimal, or a list of Decimals for multi-cell selectors."""
    if isinstance(expr, (int, float)) and not isinstance(expr, bool):
        return Decimal(str(expr))
    if not isinstance(expr, dict) or len(expr) != 1:
        raise ValueError(f"bad expression {expr!r}")
    op, arg = next(iter(expr.items()))
    if op == "cell":
        return wb.cell(*arg)
    if op == "cells":                         # one row, several columns
        sheet, where, columns = arg
        return [wb.cell(sheet, where, c) for c in columns]
    if op == "column":                        # several rows, one column
        sheet, where, column = arg
        rows = wb.rows(sheet, where)
        if rows.empty:
            raise ValueError(f"{sheet}{where}: no rows")
        return [to_decimal(v) for v in rows[column]]
    if op == "list":                          # explicit list of single-value expressions
        vals = [evaluate(a, wb) for a in arg]
        if any(isinstance(v, list) for v in vals):
            raise ValueError("list items must be single values")
        return vals
    if op == "count":
        sheet, where = arg
        return Decimal(len(wb.rows(sheet, where)))
    if op in ("min", "max", "sum", "mean"):
        vals = evaluate(arg, wb)
        vals = vals if isinstance(vals, list) else [vals]
        return {"min": min(vals), "max": max(vals), "sum": sum(vals, Decimal(0)),
                "mean": sum(vals, Decimal(0)) / len(vals)}[op]
    if op in ("add", "sub", "mul", "div"):
        vals = [evaluate(a, wb) for a in arg]
        if any(isinstance(v, list) for v in vals):
            raise ValueError(f"{op} needs single values")
        out = vals[0]
        for v in vals[1:]:
            out = {"add": out + v, "sub": out - v, "mul": out * v, "div": out / v}[op]
        return out
    if op == "wmean":
        v, w = evaluate(arg["values"], wb), evaluate(arg["weights"], wb)
        if len(v) != len(w):
            raise ValueError("wmean: values and weights differ in length")
        return sum((a * b for a, b in zip(v, w)), Decimal(0)) / sum(w, Decimal(0))
    if op == "round":
        val, nd = evaluate(arg[0], wb), int(arg[1])
        return val.quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)
    raise ValueError(f"unknown operation {op!r}")


def rounded_like(token: Token, value: Decimal) -> Decimal:
    q = Decimal(1).scaleb(-token.decimals)
    if token.kind == "sci":
        value = value.scaleb(-token.exponent)
    return value.quantize(q, rounding=ROUND_HALF_UP)


# --------------------------------------------------------------------------- the check

@dataclass
class Result:
    rows: list = field(default_factory=list)       # one per claim occurrence
    unmapped: list = field(default_factory=list)   # tokens no claim covers
    ignored: list = field(default_factory=list)    # tokens skipped by an ignore rule
    notes: list = field(default_factory=list)

    def count(self, status):
        return sum(r["status"] == status for r in self.rows)

    @property
    def failures(self):
        bad = {"MISMATCH", "ANCHOR_NOT_FOUND", "AMBIGUOUS", "ERROR", "TODO", "DUPLICATE"}
        return sum(r["status"] in bad for r in self.rows) + len(self.unmapped)

    @property
    def passed(self):
        return self.failures == 0


def context(text, start, end, width=45):
    return text[max(0, start - width):min(len(text), end + width)]


def run_check(raw_text: str, wb: Workbook, config: dict) -> Result:
    res = Result()
    text = normalise(raw_text)
    scope = config.get("scope") or {}
    if scope.get("start_at"):
        m = re.search(scope["start_at"], text)
        if not m:
            res.notes.append(f"scope.start_at {scope['start_at']!r} not found; checking from the start")
        else:
            text = text[m.start():]
    if scope.get("stop_at"):
        m = re.search(scope["stop_at"], text)
        if not m:
            res.notes.append(f"scope.stop_at {scope['stop_at']!r} not found; checking to the end")
        else:
            text = text[:m.start()]

    tokens = tokenise(text)
    rules = list(DEFAULT_IGNORES) if config.get("use_default_ignores", True) else []
    for r in config.get("ignore", []):
        if not r.get("reason"):
            raise ValueError(f"ignore rule {r.get('pattern')!r} needs a reason")
        rules.append((f"user: {r['reason']}", r["pattern"]))
    apply_ignores(text, tokens, rules)
    res.ignored = [dict(number=t.raw, rule=t.ignored_by, context=context(text, t.start, t.end))
                   for t in tokens if t.ignored_by]
    live = [t for t in tokens if not t.ignored_by]

    seen_ids = set()
    for claim in config.get("claims", []):
        cid = str(claim.get("id", ""))
        base = dict(id=cid, text=claim.get("text", ""), source="", workbook_value="", rounded="",
                    anchor="", context="", detail="")
        if not cid or cid in seen_ids:
            res.rows.append({**base, "status": "ERROR", "detail": "missing or repeated claim id"})
            continue
        seen_ids.add(cid)
        try:
            want = parse_claim_text(claim["text"])
        except (KeyError, ValueError) as exc:
            res.rows.append({**base, "status": "ERROR", "detail": str(exc)})
            continue
        literal = claim.get("literal")
        todo = claim.get("value") == "TODO" or (literal is None and "value" not in claim)
        value, source = None, ""
        if literal is not None:
            source = f"literal: {literal}"
        elif not todo:
            source = json.dumps(claim["value"], separators=(",", ":"))
            try:
                value = evaluate(claim["value"], wb)
                if isinstance(value, list):
                    raise ValueError("expression gives several values; wrap it in min, max, sum or mean")
            except (KeyError, ValueError, IndexError, TypeError, ZeroDivisionError) as exc:
                res.rows.append({**base, "source": source, "status": "ERROR", "detail": str(exc)})
                continue
        anchors = claim.get("anchors") or ([claim["anchor"]] if claim.get("anchor") else [])
        if not anchors:
            res.rows.append({**base, "source": source, "status": "ERROR", "detail": "claim has no anchor"})
            continue
        for anchor in anchors:
            a = normalise(anchor)
            row = {**base, "source": source, "anchor": a}
            if len(re.sub(r"\s", "", a.replace(normalise(str(claim["text"])), "", 1))) < 3:
                res.rows.append({**row, "status": "ERROR",
                                 "detail": "anchor must hold some text around the number"})
                continue
            # An anchor may not start or end in the middle of a number or word ("0.6%" inside "10.6%").
            pattern = (r"(?<![\w.,])" if re.match(r"\w", a) else "") + re.escape(a) + (r"(?!\w)" if re.search(r"\w$", a) else "")
            spans = [(m.start(), m.end()) for m in re.finditer(pattern, text)]
            if not spans:
                res.rows.append({**row, "status": "ANCHOR_NOT_FOUND",
                                 "detail": "anchor text is not in the manuscript scope"})
                continue
            for s, e in spans:
                inside = [t for t in live if t.start >= s and t.end <= e and t.key() == want.key()]
                occ = {**row, "context": context(text, s, e, 25)}
                nth = claim.get("nth")          # which of several equal numbers inside the anchor (1 = first)
                if nth and 1 <= int(nth) <= len(inside):
                    inside = [inside[int(nth) - 1]]
                if len(inside) != 1:
                    res.rows.append({**occ, "status": "AMBIGUOUS",
                                     "detail": f"anchor holds {len(inside)} tokens printed as {want.raw}"})
                    continue
                tok = inside[0]
                if tok.claim_id:
                    res.rows.append({**occ, "status": "DUPLICATE",
                                     "detail": f"number already consumed by claim {tok.claim_id}"})
                    continue
                tok.claim_id = cid
                if literal is not None:
                    res.rows.append({**occ, "status": "LITERAL"})
                elif todo:
                    res.rows.append({**occ, "status": "TODO", "detail": "claim has no workbook value yet"})
                else:
                    shown = rounded_like(tok, value)
                    ok = shown == tok.value
                    res.rows.append({**occ, "workbook_value": str(value),
                                     "rounded": str(shown), "status": "MATCH" if ok else "MISMATCH"})
    res.unmapped = [dict(number=t.raw, position=t.start, context=context(text, t.start, t.end))
                    for t in live if not t.claim_id]
    return res


def check_workbook_against_csvs(workbook_path, results_dir):
    """Each sheet listed in 00_Table_Index must equal the CSV it was compiled from."""
    problems = []
    sheets = pd.read_excel(workbook_path, sheet_name=None)
    index = sheets.get("00_Table_Index")
    if index is None:
        return ["workbook has no 00_Table_Index sheet; cannot compare with CSVs"]
    listed = set()
    for _, r in index.iterrows():
        name, rel = str(r["Sheet_Name"]), str(r["Source_CSV"])
        listed.add(rel)
        csv_path = Path(results_dir) / rel
        if not csv_path.exists():
            problems.append(f"{name}: source CSV {rel} is missing")
            continue
        try:
            pd.testing.assert_frame_equal(sheets[name], pd.read_csv(csv_path), check_dtype=False,
                                          check_exact=False, rtol=1e-12, atol=0)
        except (AssertionError, KeyError) as exc:
            problems.append(f"{name}: differs from {rel} ({str(exc).splitlines()[0]})")
    for f in sorted(Path(results_dir).rglob("*.csv")):
        rel = str(f.relative_to(results_dir))
        if rel not in listed:
            problems.append(f"{rel}: CSV exists but is not in the workbook (recompile the workbook)")
    return problems


# --------------------------------------------------------------------------- built-in control

def selftest():
    """Known-answer control. Returns a list of failures (empty when the harness behaves)."""
    wb = Workbook({"t": pd.DataFrame({
        "grp": ["a", "b", "c"], "pct": [42.18, 53.85, 0.0], "n": [633, 585, 14],
        "p": [3.138612e-05, 0.5, 1.0], "edge": [23.35, 1.0, 1.0], "tiny": [0.06, 0.0, 0.0]})})
    text = ("Group a was 42.2% of 633 cells (Smith et al., 2021; Figure 2A). Group b was 54.0% at P14. "
            "Group c was 0.0% with FDR = 3.1 × 10−5. Edge is 23.3 units. Tiny was 0.0% here. "
            "Window of 250 kb in Npy1r. Total 1,232 cells. Weighted 47.2% overall. Stray 77.7 value.")
    cfg = {"claims": [
        {"id": "match", "text": "42.2", "anchors": ["a was 42.2%"], "value": {"cell": ["t", {"grp": "a"}, "pct"]}},
        {"id": "int", "text": "633", "anchors": ["of 633 cells"], "value": {"cell": ["t", {"grp": "a"}, "n"]}},
        {"id": "mismatch", "text": "54.0", "anchors": ["b was 54.0%"], "value": {"cell": ["t", {"grp": "b"}, "pct"]}},
        {"id": "zero", "text": "0.0", "anchors": ["c was 0.0%"], "value": {"cell": ["t", {"grp": "c"}, "pct"]}},
        {"id": "sci", "text": "3.1 x 10-5", "anchors": ["FDR = 3.1 x 10-5"], "value": {"cell": ["t", {"grp": "a"}, "p"]}},
        {"id": "half_up", "text": "23.3", "anchors": ["Edge is 23.3"], "value": {"cell": ["t", {"grp": "a"}, "edge"]}},
        {"id": "false_zero", "text": "0.0", "anchors": ["Tiny was 0.0%"], "value": {"cell": ["t", {"grp": "a"}, "tiny"]}},
        {"id": "literal", "text": "250", "anchors": ["Window of 250 kb"], "literal": "method parameter"},
        {"id": "sum", "text": "1,232", "anchors": ["Total 1,232 cells"], "value": {"sum": {"column": ["t", {}, "n"]}}},
        {"id": "wmean", "text": "47.2", "anchors": ["Weighted 47.2%"],
         "value": {"wmean": {"values": {"column": ["t", {}, "pct"]}, "weights": {"column": ["t", {}, "n"]}}}},
        {"id": "lost", "text": "9.9", "anchors": ["this sentence is not there 9.9"], "value": 9.9},
    ]}
    res = run_check(text, wb, cfg)
    got = {r["id"]: r["status"] for r in res.rows}
    want = {"match": "MATCH", "int": "MATCH", "mismatch": "MISMATCH", "zero": "MATCH", "sci": "MATCH",
            "half_up": "MISMATCH", "false_zero": "MISMATCH", "literal": "LITERAL", "sum": "MATCH",
            "wmean": "MATCH", "lost": "ANCHOR_NOT_FOUND"}
    fails = [f"claim {k}: expected {v}, got {got.get(k)}" for k, v in want.items() if got.get(k) != v]
    if [u["number"] for u in res.unmapped] != ["77.7"]:
        fails.append(f"unmapped numbers: expected ['77.7'], got {[u['number'] for u in res.unmapped]}")
    ign = sorted(i["number"] for i in res.ignored)
    if ign != ["2021"]:
        fails.append(f"ignored numbers: expected ['2021'], got {ign}")
    if res.passed:
        fails.append("a check with known mismatches reported a pass")
    # zero-failure case: a clean manuscript must pass
    clean = run_check("Group a was 42.2% and group c was 0.0%.", wb, {"claims": cfg["claims"][:1] + [cfg["claims"][3]]})
    if not clean.passed:
        fails.append("a clean manuscript did not pass")
    # .docx reader
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "t.docx"
        with zipfile.ZipFile(p, "w") as z:
            z.writestr("word/document.xml",
                       '<w:document><w:body><w:p><w:r><w:t>Value 42.2% of </w:t></w:r><w:r><w:t>633</w:t></w:r>'
                       '<w:del><w:r><w:delText>999</w:delText></w:r></w:del></w:p>'
                       '<w:p><w:r><w:t xml:space="preserve">p = 10</w:t></w:r><w:r><w:t>-5</w:t></w:r></w:p></w:body></w:document>')
        if read_docx(p) != "Value 42.2% of 633\np = 10-5":
            fails.append(f".docx reader returned {read_docx(p)!r}")
    return fails


# --------------------------------------------------------------------------- command line

def write_csv(path, rows, columns):
    with open(path, "w", newline="", encoding="utf8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manuscript", required=True, help=".docx (preferred), .pdf, .txt or .md")
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--claims", required=True, help="JSON file of claims, literals, ignore rules and scope")
    ap.add_argument("--results-dir", help="folder of source CSVs; also checks workbook == CSVs")
    ap.add_argument("--out", default="gate1_out", help="folder for the report files")
    ap.add_argument("--init", action="store_true", help="write claims.todo.json for every uncovered number")
    args = ap.parse_args(argv)

    fails = selftest()
    if fails:
        print("GATE 1 CONTROL FAILED: the harness itself is not behaving; nothing was checked.")
        for f in fails:
            print("  -", f)
        return 3
    print("control: passed (match, mismatch, zero, false zero, half-up edge, scientific notation, "
          "sum, weighted mean, literal, lost anchor, unmapped number, .docx reader)")

    try:
        config = json.loads(Path(args.claims).read_text(encoding="utf8")) if Path(args.claims).exists() else {}
        if not config and not args.init:
            print(f"claims file {args.claims} not found; run with --init to start one")
            return 2
        raw = read_manuscript(args.manuscript)
        wb = Workbook.load(args.workbook)
        res = run_check(raw, wb, config)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print("bad input:", exc)
        return 2

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "gate1_claims.csv", res.rows,
              ["id", "status", "text", "rounded", "workbook_value", "source", "anchor", "context", "detail"])
    write_csv(out / "gate1_unmapped.csv", res.unmapped, ["number", "position", "context"])
    write_csv(out / "gate1_ignored.csv", res.ignored, ["number", "rule", "context"])

    if args.init:
        todo = [{"id": f"todo_{i:03d}", "text": u["number"], "anchors": [u["context"].strip()], "value": "TODO"}
                for i, u in enumerate(res.unmapped, 1)]
        path = Path(args.claims).with_suffix(".todo.json")
        path.write_text(json.dumps({"claims": todo}, indent=1, ensure_ascii=False), encoding="utf8")
        print(f"--init: wrote {len(todo)} uncovered numbers to {path}. Trim each anchor to a short unique "
              "phrase, then give it a workbook value or a literal reason.")

    csv_problems = check_workbook_against_csvs(args.workbook, args.results_dir) if args.results_dir else []

    for n in res.notes:
        print("note:", n)
    statuses = ["MATCH", "MISMATCH", "LITERAL", "TODO", "ANCHOR_NOT_FOUND", "AMBIGUOUS", "DUPLICATE", "ERROR"]
    print("claims: " + ", ".join(f"{s} {res.count(s)}" for s in statuses if res.count(s) or s in ("MATCH", "MISMATCH")))
    covered = sum(res.count(s) for s in ("MATCH", "MISMATCH", "LITERAL", "TODO"))
    print(f"numbers in scope: {covered + len(res.unmapped)}; covered by claims {covered}; "
          f"uncovered {len(res.unmapped)}; skipped by ignore rules {len(res.ignored)}")
    for r in res.rows:
        if r["status"] == "MISMATCH":
            print(f"  MISMATCH {r['id']}: text {r['text']} but workbook {r['workbook_value']} "
                  f"(prints as {r['rounded']})  {r['source']}")
        elif r["status"] not in ("MATCH", "LITERAL"):
            print(f"  {r['status']} {r['id']}: {r['detail']}  anchor: {r['anchor'][:70]}")
    for u in res.unmapped[:25]:
        print(f"  UNCOVERED {u['number']}: ...{u['context']}...")
    if len(res.unmapped) > 25:
        print(f"  ... and {len(res.unmapped) - 25} more in {out / 'gate1_unmapped.csv'}")
    for p in csv_problems:
        print("  WORKBOOK", p)
    if args.results_dir and not csv_problems:
        print("workbook equals its source CSVs")
    if not args.results_dir:
        print("note: --results-dir not given, so the workbook was not compared with its source CSVs")
    literal_n = res.count("LITERAL")
    if literal_n:
        print(f"note: {literal_n} numbers are declared literals and bypass the workbook; a reviewer should read them")

    ok = res.passed and not csv_problems
    print("GATE 1:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
