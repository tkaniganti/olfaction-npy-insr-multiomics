#!/usr/bin/env python3
"""
Compile all summary CSV outputs from ~/olfaction_reanalysis/results/ into a single
publication-formatted multi-sheet Excel Source Data workbook for bioRxiv / eLife / Zenodo.
"""

from pathlib import Path
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = Path.home() / "olfaction_reanalysis"
RES_DIR = ROOT / "results"
OUT_XLSX = RES_DIR / "Supplementary_Data_Tables.xlsx"

NAVY_FILL = PatternFill("solid", fgColor="1B365D")
ZEBRA_FILL = PatternFill("solid", fgColor="F8FAFC")
HDR_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
BODY_FONT = Font(name="Calibri", size=10, color="1F2933")
THIN_BORDER = Border(
    top=Side(style="thin", color="CBD5E1"),
    bottom=Side(style="thin", color="CBD5E1"),
)


def style_sheet(ws):
    ws.freeze_panes = "A2"
    for cell in ws[1]:
        cell.fill = NAVY_FILL
        cell.font = HDR_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.row_dimensions[1].height = 24

    for r_idx in range(2, ws.max_row + 1):
        for c_idx in range(1, ws.max_column + 1):
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.font = BODY_FONT
            cell.border = THIN_BORDER
            if r_idx % 2 == 1:
                cell.fill = ZEBRA_FILL

    for col in ws.columns:
        max_len = max(len(str(c.value or "")) for c in col)
        ws.column_dimensions[get_column_letter(col[0].column)].width = min(max(max_len + 3, 12), 42)


def main():
    csv_files = sorted(RES_DIR.rglob("*.csv"))
    if not csv_files:
        raise FileNotFoundError(f"No CSV files found under {RES_DIR}")

    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        # Sheet 1: Index of included source data tables
        index_rows = []
        used_names = set()
        for f in csv_files:
            rel = str(f.relative_to(RES_DIR))
            raw_sheet = f.stem[:31]
            sheet = raw_sheet
            k = 1
            while sheet in used_names:
                sheet = f"{raw_sheet[:28]}_{k}"
                k += 1
            used_names.add(sheet)
            df = pd.read_csv(f)
            df.to_excel(writer, sheet_name=sheet, index=False)
            index_rows.append({"Sheet_Name": sheet, "Source_CSV": rel, "Rows": len(df), "Columns": len(df.columns)})

        idx_df = pd.DataFrame(index_rows)
        idx_df.to_excel(writer, sheet_name="00_Table_Index", index=False)

    wb = openpyxl.load_workbook(OUT_XLSX)
    # Move 00_Table_Index to the first tab
    wb._sheets.sort(key=lambda s: (0 if s.title == "00_Table_Index" else 1, s.title))
    for ws in wb.worksheets:
        style_sheet(ws)
    wb.save(OUT_XLSX)
    print(f"Compiled {len(csv_files)} CSV files into: {OUT_XLSX}")


if __name__ == "__main__":
    main()
