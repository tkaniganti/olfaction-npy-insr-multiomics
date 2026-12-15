#!/usr/bin/env python3
"""Gate 2: resolve every DOI and every GEO accession against the registries.

For each reference in the manuscript's reference list:
  - the DOI must resolve (Crossref, then doi.org, then DataCite);
  - the registry's title, first author and year must be those of the entry;
  - a retraction, withdrawal, correction or expression of concern is reported;
  - every in-text citation must have a reference entry, and every entry a citation.
For each GEO accession in the manuscript:
  - it must be declared in the expected file (capture platform, organism, citing DOI);
  - the declared capture platform must be named in GEO's own record, and no other
    capture platform may be named there unless acknowledged with a reason;
  - the declared citation must be the paper GEO links to the series.

Two kinds of control run on every invocation. An offline control feeds canned registry
answers through the same code. An online control asks the live registries questions
whose answers are known (a DOI that exists, a DOI that cannot exist, a series known to
be Drop-seq, a series number that does not exist). If either fails the gate exits 3.

Usage
  python gate2_resolve_refs.py --manuscript ms.docx --expected gates/datasets_expected.json \
         --mailto you@institution.edu [--also README.md] [--out gates/out] [--cache gates/.cache]

Exit codes: 0 pass, 1 gate failed, 2 bad input, 3 a control failed.
Standard library only (plus a PDF reader if the manuscript is a PDF).
"""

import argparse
import csv
import gzip
import hashlib
import html
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from gate_common import normalise, read_manuscript, strip_accents

DOI_RE = re.compile(r"\b10\.\d{4,9}/[^\s\"<>]+")
GSE_RE = re.compile(r"\bGSE\d{3,}\b")

# Single-cell capture and library chemistries. Keys are the words to use in the expected file.
CAPTURE = {
    "10x": r"\b10x\b|10x genomics|\bchromium\b|cell ?ranger",
    "Drop-seq": r"drop-?seq",
    "inDrop": r"\bindrops?\b",
    "Fluidigm C1": r"fluidigm|\bC1\b(?= (?:chip|ifc|system|single))",
    "Smart-seq": r"smart-?seq\d?|\bsmarter\b",
    "CEL-seq": r"cel-?seq\d?",
    "sci-RNA-seq": r"sci-?rna-?seq|split-?pool|split-?seq",
    "Seq-Well": r"seq-?well",
    "BD Rhapsody": r"rhapsody",
}
EXCLUSIVE = ["10x", "Drop-seq", "inDrop", "Fluidigm C1", "CEL-seq", "sci-RNA-seq", "Seq-Well", "BD Rhapsody"]


# --------------------------------------------------------------------------- network

class Net:
    """GET with a polite pause, retries, and an on-disk cache. Returns (status, bytes)."""

    def __init__(self, mailto="", cache_dir=None, pause=0.5):
        self.agent = f"gate2-resolver/1.0 (mailto:{mailto})" if mailto else "gate2-resolver/1.0"
        self.mailto = mailto
        self.cache = Path(cache_dir) if cache_dir else None
        if self.cache:
            self.cache.mkdir(parents=True, exist_ok=True)
        self.pause = pause
        self.last = 0.0

    def get(self, url):
        key = hashlib.sha1(url.encode()).hexdigest()
        if self.cache and (self.cache / f"{key}.status").exists():
            return int((self.cache / f"{key}.status").read_text()), (self.cache / f"{key}.body").read_bytes()
        status, body = 0, b""
        for attempt in range(4):
            wait = self.pause - (time.time() - self.last)
            if wait > 0:
                time.sleep(wait)
            self.last = time.time()
            try:
                req = urllib.request.Request(url, headers={"User-Agent": self.agent, "Accept": "*/*"})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    status, body = resp.status, resp.read()
            except urllib.error.HTTPError as exc:
                status, body = exc.code, exc.read() if exc.fp else b""
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                status, body = 0, str(exc).encode()
            if status in (0, 429) or status >= 500:
                time.sleep(2 * (attempt + 1))
                continue
            break
        if self.cache and status in (200, 404):
            (self.cache / f"{key}.status").write_text(str(status))
            (self.cache / f"{key}.body").write_bytes(body)
        return status, body


def get_json(net, url):
    status, body = net.get(url)
    if status != 200:
        return status, None
    try:
        return status, json.loads(body.decode("utf8"))
    except (ValueError, UnicodeDecodeError):
        return -1, None


# --------------------------------------------------------------------------- DOI lookups

def clean_title(t):
    return normalise(re.sub(r"<[^>]+>", "", html.unescape(t or "")))


def words(s):
    return {w for w in re.findall(r"[a-z0-9]+", strip_accents(s).lower()) if len(w) > 3}


def title_overlap(registry_title, entry_text):
    rt = words(registry_title)
    return len(rt & words(entry_text)) / len(rt) if rt else 0.0


def lookup_doi(net, doi):
    """Registry record for a DOI.

    Returns a dict with: state ("crossref", "datacite", "registered", "not_registered", "unverified"),
    and where known title, family, year, notices (list of strings).
    """
    q = urllib.parse.quote(doi, safe="/")
    mail = f"?mailto={urllib.parse.quote(net.mailto)}" if net.mailto else ""
    status, data = get_json(net, f"https://api.crossref.org/works/{q}{mail}")
    if status == 200 and data and "message" in data:
        m = data["message"]
        year = None
        for k in ("published-print", "published-online", "published", "issued"):
            parts = (m.get(k) or {}).get("date-parts") or [[None]]
            if parts[0] and parts[0][0]:
                year = int(parts[0][0]) if year is None else min(year, int(parts[0][0]))
        title = clean_title((m.get("title") or [""])[0])
        # A publisher's "new_version" entry that names the record's own DOI is the same work registered
        # again (a version of record replacing a proof), so there is no separate notice to read. Every
        # other entry, a new_version under another DOI included, still stops the gate.
        ups = m.get("updated-by", [])
        same = [u for u in ups if (u.get("type") or "").lower() == "new_version"
                and (u.get("DOI") or "").lower() == doi.lower()]
        notices = [f"{u.get('type', 'update')} ({u.get('DOI', '')})" for u in ups if u not in same]
        if re.match(r"(?i)\s*(retracted|withdrawn|removed)\b", title):
            notices.append("title marks the paper as retracted, withdrawn or removed")
        authors = m.get("author") or []
        return dict(state="crossref", title=title, year=year, notices=notices, self_version=bool(same),
                    family=(authors[0].get("family") or authors[0].get("name") or "") if authors else "")
    if status not in (404,):
        return dict(state="unverified", detail=f"Crossref answered HTTP {status}")
    status, data = get_json(net, f"https://doi.org/api/handles/{q}")
    if status == 404 or (data is not None and data.get("responseCode") != 1):
        return dict(state="not_registered")
    if status != 200:
        return dict(state="unverified", detail=f"doi.org answered HTTP {status}")
    status, data = get_json(net, f"https://api.datacite.org/dois/{q}")
    if status == 200 and data:
        a = data.get("data", {}).get("attributes", {})
        creators = a.get("creators") or [{}]
        fam = creators[0].get("familyName") or (creators[0].get("name") or "").split(",")[0]
        return dict(state="datacite", title=clean_title((a.get("titles") or [{}])[0].get("title", "")),
                    year=a.get("publicationYear"), family=fam, notices=[])
    return dict(state="registered")


def suggest_doi(net, entry_text):
    q = urllib.parse.quote(entry_text[:300])
    mail = f"&mailto={urllib.parse.quote(net.mailto)}" if net.mailto else ""
    status, data = get_json(net, f"https://api.crossref.org/works?query.bibliographic={q}&rows=3{mail}")
    if status != 200 or not data:
        return ""
    for item in data.get("message", {}).get("items", []):
        title = clean_title((item.get("title") or [""])[0])
        if title and title_overlap(title, entry_text) >= 0.8:
            return item.get("DOI", "")
    return ""


def judge_reference(entry, rec):
    """Verdict for one reference entry against its registry record. Returns (status, detail)."""
    state = rec["state"]
    if state == "not_registered":
        return "FAIL", "DOI is not registered at doi.org"
    if state == "unverified":
        return "FAIL", f"could not be checked: {rec.get('detail', '')}"
    if state == "registered":
        return "FAIL", "DOI exists but no registry gave a title to compare"
    problems = []
    if title_overlap(rec.get("title", ""), entry["text"]) < 0.8:
        problems.append(f"title differs (registry: {rec.get('title', '')[:90]!r})")
    fam = strip_accents(rec.get("family", "")).lower()
    if fam and fam not in strip_accents(entry["text"][:120]).lower():
        problems.append(f"first author differs (registry: {rec.get('family')})")
    years = entry["years"]
    note = ""
    if rec.get("year") and years:
        gap = min(abs(int(rec["year"]) - y) for y in years)
        if gap > 1:
            problems.append(f"year differs (registry: {rec['year']})")
        elif gap == 1:
            note = f"year differs by one from the registry ({rec['year']}); online and print years can differ"
    if problems:
        return "FAIL", "DOI resolves to another work: " + "; ".join(problems)
    if rec.get("notices"):
        return "FAIL", "registry lists a notice, read it before citing: " + "; ".join(rec["notices"])
    if rec.get("self_version"):
        note = (note + "; " if note else "") + "publisher registered a new version under this same DOI (no separate notice)"
    return "PASS", note


# --------------------------------------------------------------------------- manuscript parsing

def strip_trailing(doi):
    doi = doi.rstrip(".,;:)]}'\"")
    while doi.endswith(")") and doi.count("(") < doi.count(")"):
        doi = doi[:-1]
    return doi


def split_manuscript(raw):
    """(body, reference entries). Entries carry text, DOI, first word and years."""
    text = normalise(raw, keep_newlines=True)
    lines = text.split("\n")
    start = max((i for i, ln in enumerate(lines) if re.fullmatch(r"(?i)references|bibliography|literature cited", ln.strip())),
                default=None)
    if start is None:
        return normalise(text), []
    body = normalise("\n".join(lines[:start]))
    entry_start = re.compile(r"^[A-Z][A-Za-z'\-]+(?: [A-Za-z'\-]+)? [A-Z]{1,4}(?:,| [A-Z][a-z]|\.| et al)")
    entries, current = [], None
    for ln in lines[start + 1:]:
        ln = ln.strip()
        if not ln:
            continue
        # A new entry starts only once the current one holds its year: in line-wrapped text a
        # continuation line of a long author list can look like the start of an entry.
        if entry_start.match(ln) and (current is None or re.search(r"\b(?:19|20)\d{2}\b", current)):
            if current:
                entries.append(current)
            current = ln
        elif current is not None:
            if re.match(r"(?i)^(figure|fig\.|table|supplementary) ", ln) and DOI_RE.search(current):
                entries.append(current)
                current = None
                break
            current += ("" if current.endswith("-") else " ") + ln
    if current:
        entries.append(current)
    out = []
    for e in entries:
        m = DOI_RE.search(e)
        out.append(dict(text=e, doi=strip_trailing(m.group(0)) if m else "",
                        first=strip_accents(e.split(" ")[0]).lower(),
                        years=[int(y) for y in re.findall(r"\b(?:19|20)\d{2}\b", DOI_RE.sub(" ", e))]))
    return body, out


CITE_RE = re.compile(
    r"\b([A-Z][A-Za-z'\-]+)(?: et al\.?| and [A-Z][A-Za-z'\-]+)?,? \(?((?:19|20)\d{2})[a-z]?\b")


def in_text_citations(body, entries):
    known = {e["first"] for e in entries}
    found = set()
    for m in CITE_RE.finditer(body):
        name = strip_accents(m.group(1)).lower()
        explicit = " et al" in m.group(0) or " and " in m.group(0)
        if explicit or name in known:
            found.add((name, int(m.group(2))))
    return found


# --------------------------------------------------------------------------- GEO

def soft_url(acc):
    n = acc[3:]
    stub = "GSE" + (n[:-3] if len(n) > 3 else "") + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/soft/{acc}_family.soft.gz"


SOFT_KEYS = ("title", "summary", "overall_design", "type", "pubmed_id", "relation", "sample_organism",
             "platform_organism", "organism_ch1", "library_strategy", "extract_protocol_ch1",
             "description", "data_processing", "instrument_model", "molecule_ch1")


def parse_soft(body: bytes):
    rec = {k: [] for k in SOFT_KEYS}
    rec["n_samples"] = 0
    seen = set()
    with gzip.GzipFile(fileobj=__import__("io").BytesIO(body)) as fh:
        for raw in fh:
            line = raw.decode("utf8", "replace").rstrip("\n")
            if line.startswith("^SAMPLE"):
                rec["n_samples"] += 1
                continue
            m = re.match(r"!(?:Series|Sample|Platform)_(\w+) = (.*)", line)
            if not m or m.group(1) not in rec:
                continue
            key, val = m.group(1), m.group(2).strip()
            if (key, val) not in seen:           # identical protocol text repeats in every sample
                seen.add((key, val))
                rec[key].append(val)
    return rec


def lookup_geo(net, acc):
    status, body = net.get(soft_url(acc))
    if status == 404:
        return dict(state="not_found")
    if status != 200:
        return dict(state="unverified", detail=f"NCBI answered HTTP {status}")
    try:
        rec = parse_soft(body)
    except (OSError, EOFError) as exc:
        return dict(state="unverified", detail=f"SOFT file could not be read: {exc}")
    fields = ("title", "summary", "overall_design", "extract_protocol_ch1", "description", "data_processing")
    evidence = {}
    for name, pattern in CAPTURE.items():
        for f in fields:
            for val in rec[f]:
                m = re.search(pattern, val, flags=re.I)
                if m:
                    s = max(0, m.start() - 60)
                    evidence.setdefault(name, f"{f}: ...{val[s:m.end() + 60]}...")
                    break
            if name in evidence:
                break
    organisms = sorted(set(rec["sample_organism"] + rec["organism_ch1"] + rec["platform_organism"]))
    return dict(state="found", title=(rec["title"] or [""])[0], capture=evidence, organisms=organisms,
                pmids=sorted(set(rec["pubmed_id"])), n_samples=rec["n_samples"],
                strategies=sorted(set(rec["library_strategy"])), design=" ".join(rec["overall_design"])[:300])


def pmid_dois(net, pmids):
    if not pmids:
        return {}
    extra = f"&tool=gate2-resolver&email={urllib.parse.quote(net.mailto)}" if net.mailto else ""
    status, data = get_json(net, "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="
                            + ",".join(pmids) + extra)
    out = {}
    if status == 200 and data:
        for pmid in pmids:
            ids = (data.get("result", {}).get(pmid, {}) or {}).get("articleids", [])
            out[pmid] = next((i["value"].lower() for i in ids if i.get("idtype") == "doi"), "")
    return out


def judge_geo(acc, expected, rec, dois_by_pmid):
    """Verdict for one accession. Returns list of (status, detail) rows."""
    rows = []
    if rec["state"] == "not_found":
        return [("FAIL", "GEO has no such series")]
    if rec["state"] == "unverified":
        return [("FAIL", f"could not be checked: {rec.get('detail', '')}")]
    if expected is None:
        found = ", ".join(rec["capture"]) or "no capture platform named"
        return [("FAIL", f"accession is in the manuscript but not declared in the expected file (GEO text names: {found})")]
    claimed = expected.get("capture") or []
    if not claimed and expected.get("capture_note"):
        rows.append(("PASS", f"no standard capture platform declared: {expected['capture_note']}"))
    elif not claimed:
        rows.append(("FAIL", "expected file declares no capture platform; name one, or give capture_note "
                             "for an assay outside the list"))
    for c in claimed:
        if c not in CAPTURE:
            rows.append(("FAIL", f"unknown capture name {c!r}; use one of {', '.join(CAPTURE)}"))
        elif c in rec["capture"]:
            rows.append(("PASS", f"{c} named in GEO ({rec['capture'][c][:150]})"))
        elif not rec["capture"] and expected.get("capture_checked_by_hand"):
            # GEO's record is silent on the platform: accept a documented check against the paper.
            rows.append(("PASS", f"GEO's record names no capture platform; {c} confirmed by hand: "
                                 f"{expected['capture_checked_by_hand']}"))
        else:
            named = ", ".join(rec["capture"]) or "none"
            rows.append(("FAIL", f"declared {c} is not named in GEO's record; capture platforms named there: {named}"))
    ok_extra = expected.get("also_present_ok") or {}
    for c in EXCLUSIVE:
        if c in rec["capture"] and c not in claimed and c not in ok_extra:
            rows.append(("FAIL", f"GEO's record also names {c} ({rec['capture'][c][:150]}); declare it or "
                                 "acknowledge it under also_present_ok with a reason"))
    org = expected.get("organism")
    if org and org not in rec["organisms"]:
        rows.append(("FAIL", f"declared organism {org!r}, GEO lists {rec['organisms']}"))
    cite = (expected.get("citation_doi") or "").lower()
    linked = {d for d in dois_by_pmid.values() if d}
    if not cite:
        rows.append(("FAIL", "expected file declares no citation DOI for this accession"))
    elif not rec["pmids"]:
        rows.append(("FAIL", "GEO links no publication to this series; confirm the citation by hand and record "
                             "it under citation_checked_by_hand") if not expected.get("citation_checked_by_hand")
                    else ("PASS", f"citation confirmed by hand: {expected['citation_checked_by_hand']}"))
    elif cite in linked:
        rows.append(("PASS", f"GEO links PMID {', '.join(rec['pmids'])} with DOI {cite}"))
    elif expected.get("citation_checked_by_hand"):
        # For example GEO links the preprint and the manuscript cites the journal version.
        rows.append(("PASS", f"GEO links DOI {', '.join(sorted(linked)) or 'unknown'}; declared {cite} confirmed "
                             f"by hand: {expected['citation_checked_by_hand']}"))
    else:
        rows.append(("FAIL", f"declared citation {cite}, but GEO links PMID {', '.join(rec['pmids'])} "
                             f"with DOI {', '.join(sorted(linked)) or 'unknown'}"))
    return rows


# --------------------------------------------------------------------------- the gate

def run_gate(raw_texts, expected, net):
    """raw_texts: list of (label, raw text); the first is the manuscript. Returns report rows."""
    rows = []
    body, entries = split_manuscript(raw_texts[0][1])
    all_text = " ".join(normalise(t) for _, t in raw_texts)

    def add(kind, item, status, detail):
        rows.append(dict(kind=kind, item=item, status=status, detail=detail))

    if not entries:
        add("references", "reference list", "FAIL", "no reference list found under a 'References' heading")
    seen_doi = set()
    for e in entries:
        label = e["text"][:70]
        if not e["doi"]:
            hint = suggest_doi(net, e["text"])
            add("reference", label, "FAIL", "entry has no DOI" + (f"; Crossref suggests {hint}" if hint else ""))
            continue
        seen_doi.add(e["doi"].lower())
        rec = lookup_doi(net, e["doi"])
        status, detail = judge_reference(e, rec)
        if status == "FAIL" and rec["state"] == "not_registered":
            hint = suggest_doi(net, e["text"].replace(e["doi"], ""))
            if hint:
                detail += f"; Crossref's match for this entry is {hint}"
        add("reference", f"{label} [{e['doi']}]", status, detail)

    cited = in_text_citations(body, entries)
    listed = {(e["first"], y) for e in entries for y in e["years"]}
    for name, year in sorted(cited):
        if (name, year) not in listed:
            add("citation", f"{name.title()} {year}", "FAIL", "cited in the text but not in the reference list")
    for e in entries:
        if not any((e["first"], y) in cited for y in e["years"]):
            add("citation", e["text"][:70], "FAIL", "in the reference list but never cited in the text")

    for doi in sorted({strip_trailing(d).lower() for d in DOI_RE.findall(all_text)} - seen_doi):
        rec = lookup_doi(net, doi)
        if rec["state"] in ("crossref", "datacite"):
            add("other DOI", doi, "PASS", f"registered at {rec['state']}: {rec.get('title', '')[:90]}")
        elif rec["state"] == "registered":
            add("other DOI", doi, "PASS", "registered at doi.org (no title available)")
        else:
            add("other DOI", doi, "FAIL", "DOI is not registered" if rec["state"] == "not_registered"
                else f"could not be checked: {rec.get('detail', '')}")

    datasets = (expected or {}).get("datasets", {})
    in_text = sorted(set(GSE_RE.findall(all_text)))
    for acc in in_text:
        rec = lookup_geo(net, acc)
        dois = pmid_dois(net, rec.get("pmids", [])) if rec["state"] == "found" else {}
        for status, detail in judge_geo(acc, datasets.get(acc), rec, dois):
            add("GEO", acc, status, detail)
    for acc in sorted(set(datasets) - set(in_text)):
        add("GEO", acc, "FAIL", "declared in the expected file but absent from the manuscript")
    return rows


# --------------------------------------------------------------------------- controls

class FakeNet:
    mailto = ""

    def __init__(self, table):
        self.table = table

    def get(self, url):
        for key, val in self.table.items():
            if key in url:
                return val
        return 404, b""


def _soft(lines):
    return gzip.compress("\n".join(lines).encode())


def offline_control():
    cr = lambda title, fam, year, extra=None: (200, json.dumps({"message": dict(
        {"title": [title], "author": [{"family": fam}], "issued": {"date-parts": [[year]]}}, **(extra or {}))}).encode())
    net = FakeNet({
        "works/10.1000/good": cr("Neuropeptide Y functions as a <i>neuroproliferative</i> factor", "Hansel", 2001),
        "works/10.1000/wrong": cr("Ferroptosis as a mechanism of neurodegeneration", "Jakaria", 2021),
        "works/10.1000/retracted": cr("Insulin tunes olfactory neurons in fasted rodents", "Lopez", 2019,
                                      {"updated-by": [{"type": "retraction", "DOI": "10.1000/notice"}]}),
        "handles/10.1000/datacite": (200, b'{"responseCode": 1}'),
        "datacite.org/dois/10.1000/datacite": (200, json.dumps({"data": {"attributes": {
            "titles": [{"title": "Code and source data"}], "creators": [{"familyName": "Author"}],
            "publicationYear": 2026}}}).encode()),
        "query.bibliographic": (200, json.dumps({"message": {"items": [
            {"DOI": "10.1000/found", "title": ["Modulation of spontaneous activity of rat olfactory neurons"]}]}}).encode()),
        "GSE100001/soft": (200, _soft(["^SERIES = GSE100001", "!Series_title = Mucosa atlas",
                                       "!Series_overall_design = Eight Drop-seq runs from whole mucosa",
                                       "!Series_pubmed_id = 111", "^SAMPLE = GSM1", "!Sample_organism_ch1 = Mus musculus"])),
        "GSE100002/soft": (200, _soft(["^SERIES = GSE100002", "!Series_title = Bulk tissue",
                                       "!Series_overall_design = Total RNA from tissue", "^SAMPLE = GSM2",
                                       "!Sample_organism_ch1 = Danio rerio"])),
        "esummary.fcgi": (200, json.dumps({"result": {"111": {"articleids": [{"idtype": "doi", "value": "10.1000/GOOD"}]}}}).encode()),
    })
    ms = "\n".join([
        "Body text cites Hansel et al., 2001 and Jakaria et al. (2021) and Lopez et al., 2019 and Ghost et al., 2020.",
        "Data are in GSE100001 and GSE100002 and GSE100003. Code at 10.1000/datacite.",
        "References",
        "Hansel DE, Eipper BA. 2001. Neuropeptide Y functions as a neuroproliferative factor. Nature. doi:10.1000/good.",
        "Jakaria M, Bush A. 2021. Sensitivity of olfactory neurons is tuned by Neuropeptide Y. J Neurochem. doi:10.1000/wrong.",
        "Lopez A, Kim B. 2019. Insulin tunes olfactory neurons in fasted rodents. J Test. doi:10.1000/retracted.",
        "Savigner A, Ma M. 2009. Modulation of spontaneous activity of rat olfactory neurons. J Neurophysiol. doi:10.1000/dead.",
        "Unused QQ, Other R. 2015. A paper that the text never cites at all. J Test. doi:10.1000/good.",
    ])
    expected = {"datasets": {
        "GSE100001": {"capture": ["10x"], "organism": "Mus musculus", "citation_doi": "10.1000/good"},
        "GSE100002": {"capture": ["Drop-seq"], "organism": "Mus musculus", "citation_doi": "10.1000/good"}}}
    rows = run_gate([("ms", ms)], expected, net)
    by = lambda kind, frag: [r for r in rows if r["kind"] == kind and frag in r["item"]]
    def want(cond, msg, fails):
        if not cond:
            fails.append(msg)
    f = []
    want(by("reference", "Hansel")[0]["status"] == "PASS", "a correct reference did not pass", f)
    want("another work" in by("reference", "Jakaria")[0]["detail"], "a DOI for another paper was not caught", f)
    want("notice" in by("reference", "Lopez")[0]["detail"], "a retraction notice was not caught", f)
    want("not registered" in by("reference", "Savigner")[0]["detail"]
         and "10.1000/found" in by("reference", "Savigner")[0]["detail"], "a dead DOI or its suggestion was missed", f)
    want(any(r["status"] == "FAIL" and "not in the reference list" in r["detail"] for r in by("citation", "Ghost")),
         "a citation without a reference entry was not caught", f)
    want(any("never cited" in r["detail"] for r in by("citation", "Unused")), "an uncited reference was not caught", f)
    want(by("other DOI", "10.1000/datacite")[0]["status"] == "PASS", "a DataCite DOI was not resolved", f)
    g1 = " | ".join(r["detail"] for r in by("GEO", "GSE100001"))
    want("declared 10x is not named" in g1 and "also names Drop-seq" in g1, "a wrong capture platform was not caught", f)
    want("GEO links PMID 111 with DOI 10.1000/good" in g1, "the GEO-linked citation was not confirmed", f)
    g2 = " | ".join(r["detail"] for r in by("GEO", "GSE100002"))
    want("capture platforms named there: none" in g2, "zero case: a record naming no platform was not reported as none", f)
    want("declared organism" in g2 and "links no publication" in g2, "organism or missing citation was not caught", f)
    want("no such series" in by("GEO", "GSE100003")[0]["detail"], "a missing series was not caught", f)
    # publisher notices: a new_version under the record's own DOI passes; any other notice still fails
    one = lambda extra: lookup_doi(FakeNet({"works/10.1000/v": cr("Coordination of receptor choice", "Dang", 2018,
                                                                  {"updated-by": extra})}), "10.1000/v")
    ent = dict(text="Dang P, Fisher SA. 2018. Coordination of receptor choice. PLoS Genet.", years=[2018], doi="10.1000/v")
    try:
        a = judge_reference(ent, one([{"type": "new_version", "DOI": "10.1000/V"}]))
        b = judge_reference(ent, one([{"type": "new_version", "DOI": "10.1000/other"}]))
        c = judge_reference(ent, one([{"type": "new_version", "DOI": "10.1000/v"}, {"type": "correction", "DOI": "10.1000/c"}]))
        want(a[0] == "PASS", "a new_version entry under the record's own DOI was not accepted", f)
        want(b[0] == "FAIL", "a new_version entry under another DOI was accepted", f)
        want(c[0] == "FAIL" and "correction" in c[1], "a correction beside a self new_version was not caught", f)
    except Exception as exc:
        f.append(f"notice control could not run: {exc!r}")
    # by-hand allowances: accepted only where GEO is silent or links another version, never against GEO
    silent = dict(state="found", capture={}, organisms=["Danio rerio"], pmids=["9"])
    hand = {"capture": ["10x"], "capture_checked_by_hand": "paper Methods", "organism": "Danio rerio",
            "citation_doi": "10.1000/journal", "citation_checked_by_hand": "GEO links the preprint"}
    want(all(st == "PASS" for st, _ in judge_geo("GSE1", hand, silent, {"9": "10.1000/preprint"})),
         "a documented by-hand check was not accepted where GEO is silent", f)
    named = dict(silent, capture={"Drop-seq": "overall_design: Drop-seq runs"})
    want(any(st == "FAIL" for st, _ in judge_geo("GSE1", hand, named, {"9": "10.1000/preprint"})),
         "a by-hand note overrode a platform that GEO names", f)
    # zero-failure case
    clean = run_gate([("ms", "Text cites Hansel et al., 2001.\nReferences\nHansel DE, Eipper BA. 2001. Neuropeptide Y functions "
                             "as a neuroproliferative factor. Nature. doi:10.1000/good.")], {"datasets": {}}, net)
    want(all(r["status"] == "PASS" for r in clean) and clean, "a clean manuscript did not pass", f)
    return f


def online_control(net):
    f = []
    good = lookup_doi(net, "10.1038/35073601")
    if not (good["state"] == "crossref" and good.get("family", "").lower() == "hansel" and good.get("year") == 2001):
        f.append(f"known DOI 10.1038/35073601 did not come back as Hansel 2001 (got {good})")
    dead = lookup_doi(net, "10.9999/gate2.negative.control")
    if dead["state"] != "not_registered":
        f.append(f"a DOI that cannot exist came back as {dead['state']}")
    geo = lookup_geo(net, "GSE151346")
    if not (geo["state"] == "found" and "Drop-seq" in geo.get("capture", {})):
        f.append(f"GSE151346 did not come back as Drop-seq (got {geo.get('state')}, {list(geo.get('capture', {}))})")
    none = lookup_geo(net, "GSE999999999")
    if none["state"] != "not_found":
        f.append(f"a series number that does not exist came back as {none['state']}")
    return f


# --------------------------------------------------------------------------- command line

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manuscript", required=True, help=".docx (preferred), .pdf, .txt or .md")
    ap.add_argument("--expected", required=True, help="JSON: what the manuscript claims about each GEO series")
    ap.add_argument("--also", nargs="*", default=[], help="other files whose DOIs and accessions are checked (README.md)")
    ap.add_argument("--mailto", default="", help="your e-mail, sent to Crossref and NCBI as they request")
    ap.add_argument("--out", default="gate2_out")
    ap.add_argument("--cache", help="folder to keep registry answers between runs")
    ap.add_argument("--control-only", action="store_true", help="run the offline control and stop (no network)")
    args = ap.parse_args(argv)

    fails = offline_control()
    if fails:
        print("GATE 2 OFFLINE CONTROL FAILED: the resolver logic is not behaving; nothing was checked.")
        for x in fails:
            print("  -", x)
        return 3
    print("offline control: passed (correct reference, wrong paper, retraction notice, dead DOI with suggestion, "
          "DataCite DOI, citation without entry, uncited entry, wrong platform, no platform named, organism, "
          "GEO-linked citation, missing series, clean manuscript)")
    if args.control_only:
        return 0

    try:
        expected = json.loads(Path(args.expected).read_text(encoding="utf8"))
        texts = [(args.manuscript, read_manuscript(args.manuscript))]
        texts += [(p, Path(p).read_text(encoding="utf8")) for p in args.also]
    except (OSError, ValueError) as exc:
        print("bad input:", exc)
        return 2

    net = Net(mailto=args.mailto or expected.get("mailto", ""), cache_dir=args.cache)
    fails = online_control(Net(mailto=net.mailto))          # controls never read the cache
    if fails:
        print("GATE 2 ONLINE CONTROL FAILED: the registries could not be read reliably from here; nothing was checked.")
        for x in fails:
            print("  -", x)
        return 3
    print("online control: passed (known DOI, impossible DOI, known Drop-seq series, impossible series)")

    rows = run_gate(texts, expected, net)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "gate2_report.csv", "w", newline="", encoding="utf8") as fh:
        w = csv.DictWriter(fh, fieldnames=["kind", "item", "status", "detail"])
        w.writeheader()
        w.writerows(rows)
    n_fail = sum(r["status"] == "FAIL" for r in rows)
    for kind in ("reference", "citation", "other DOI", "GEO"):
        sub = [r for r in rows if r["kind"] == kind]
        print(f"{kind}: {sum(r['status'] == 'PASS' for r in sub)} pass, {sum(r['status'] == 'FAIL' for r in sub)} fail")
    for r in rows:
        if r["status"] == "FAIL":
            print(f"  FAIL {r['kind']} {r['item']}: {r['detail']}")
        elif r["detail"] and r["kind"] == "reference":
            print(f"  note {r['item']}: {r['detail']}")
    print(f"report: {out / 'gate2_report.csv'}")
    print("GATE 2:", "PASS" if n_fail == 0 and rows else "FAIL")
    return 0 if n_fail == 0 and rows else 1


if __name__ == "__main__":
    sys.exit(main())
