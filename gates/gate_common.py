#!/usr/bin/env python3
"""Shared text handling for the submission gates.

Reads a manuscript (.docx, .pdf, .txt, .md) into plain text and normalises it
so that anchors copied from the manuscript match whatever the file format.
Standard library only, except for PDF input (pypdfium2, pypdf or pdfplumber).
"""

import html
import re
import unicodedata
import zipfile
from collections import Counter
from pathlib import Path

DASHES = dict.fromkeys(map(ord, "‐‑‒–—−﹣－"), "-")
OTHER = {
    ord("×"): "x",        # multiplication sign
    ord(" "): " ", ord(" "): " ", ord(" "): " ", ord("​"): "",
    ord("‘"): "'", ord("’"): "'", ord("“"): '"', ord("”"): '"',
}


def read_docx(path: Path) -> str:
    """Paragraph text of a .docx, one paragraph per line. Deleted (tracked) text is skipped."""
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml").decode("utf8")
    out = []
    for p in re.findall(r"<w:p[ >].*?</w:p>", xml, flags=re.S):
        p = re.sub(r"<w:tab/>", "<w:t> </w:t>", p)
        p = re.sub(r"<w:br[^>]*/>", "<w:t> </w:t>", p)
        runs = re.findall(r"<w:t(?: [^>]*)?>(.*?)</w:t>", p, flags=re.S)
        out.append(html.unescape("".join(runs)))
    return "\n".join(out)


def read_pdf(path: Path) -> str:
    try:
        import pypdfium2
        pdf = pypdfium2.PdfDocument(str(path))
        pages = [pdf[i].get_textpage().get_text_range() for i in range(len(pdf))]
    except ImportError:
        try:
            import pypdf
            pages = [pg.extract_text() or "" for pg in pypdf.PdfReader(str(path)).pages]
        except ImportError:
            import pdfplumber
            with pdfplumber.open(str(path)) as pdf:
                pages = [pg.extract_text() or "" for pg in pdf.pages]
    text = "\n".join(pages).replace("\r\n", "\n").replace("\r", "\n")
    # Some extractors mark a hyphen at a line break with U+FFFE or a soft hyphen.
    text = re.sub("[￾­]\n?", "-", text)
    # Drop running headers and footers: identical lines on three or more pages, and "Page N".
    lines = [ln.strip() for ln in text.split("\n")]
    repeated = {ln for ln, n in Counter(lines).items() if n >= 3 and len(ln) > 8}
    kept = [ln for ln in lines if ln not in repeated and not re.fullmatch(r"Page \d+", ln)]
    text = "\n".join(kept)
    # A line that ends in a hyphen continues on the next line without a space.
    return re.sub(r"-\n(?=\S)", "-", text)


def read_manuscript(path) -> str:
    """Raw text with newlines kept (paragraphs for .docx, lines for .pdf)."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".docx":
        return read_docx(path)
    if suffix == ".pdf":
        return read_pdf(path)
    return path.read_text(encoding="utf8")


def normalise(text: str, keep_newlines: bool = False) -> str:
    """One canonical spelling: NFKC, ASCII hyphen, 'x' for the times sign, single spaces."""
    text = unicodedata.normalize("NFKC", text).translate(DASHES).translate(OTHER)
    if keep_newlines:
        return "\n".join(re.sub(r"[ \t\f\v]+", " ", ln).strip() for ln in text.split("\n"))
    return re.sub(r"\s+", " ", text).strip()


def strip_accents(s: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c))
