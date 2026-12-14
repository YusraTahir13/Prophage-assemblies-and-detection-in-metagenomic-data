import csv
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

folder = Path(".")

files = [
    "gtdbtk.bac120.summary.tsv",
    "gtdbtk.bac120.markers_summary.tsv",
    "gtdbtk.ar53.markers_summary.tsv",
    "gtdbtk.bac120.tree.mapping.tsv",
]

for filename in files:
    source = folder / filename
    output = source.with_suffix(".xlsx")

    if not source.exists():
        print(f"SKIPPED: {filename} not found")
        continue

    wb = Workbook()
    ws = wb.active
    ws.title = "GTDB-Tk Data"

    with source.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            ws.append(row)

    # Header formatting
    for cell in ws[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="1F4E78")
        cell.alignment = Alignment(wrap_text=True, vertical="center")

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    ws.row_dimensions[1].height = 35

    # Column widths and cell wrapping
    for column in ws.columns:
        letter = get_column_letter(column[0].column)
        max_length = max(len(str(c.value or "")) for c in column)
        ws.column_dimensions[letter].width = min(max(max_length + 2, 12), 55)

        for cell in column[1:]:
            cell.alignment = Alignment(wrap_text=True, vertical="top")

    wb.save(output)
    print(f"CREATED: {output} | Rows: {ws.max_row - 1} | Columns: {ws.max_column}")

print("\nConversion finished. Original TSV files were not modified.")
