"""Export the published supplementary tables without changing their values."""
import csv
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

OUTPUT = Path(__file__).resolve().parent
TABLES = (
    (2, "hbf_gwas_unconditional.csv", 1, 4000),
    (3, "hbf_gwas_conditional.csv", 1, 4000),
    (4, "candidate_pain_variants.csv", 2, 122),
)


def read_table(path, header_index):
    with ZipFile(path) as workbook:
        strings = ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"))
        shared = ["".join(item.itertext()) for item in strings]
        sheet = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))

    rows = []
    for row in sheet.findall(".//{*}row"):
        values = {}
        for cell in row:
            value = cell.find("{*}v")
            if value is not None:
                column = cell.attrib["r"].rstrip("0123456789")
                values[column] = (
                    shared[int(value.text)] if cell.get("t") == "s" else value.text
                )
        rows.append(values)

    header = rows[header_index]
    data = []
    for row in rows[header_index + 1:]:
        first_cell = row.get("A", "")
        is_gwas_row = row.get("B", "").isdecimal() and "L" in row
        if is_gwas_row or (header.get("A") == "SNP" and first_cell.startswith("rs")):
            data.append([row.get(column, "") for column in header])
    return list(header.values()), data


def main():
    for supplement, filename, header_index, expected_count in TABLES:
        source = OUTPUT.parent / f"advancesadv2021004634-suppl{supplement}.xlsx"
        header, rows = read_table(source, header_index)
        if len(rows) != expected_count:
            raise ValueError(f"{source.name} has {len(rows)} data rows, expected {expected_count}")
        destination = OUTPUT / filename
        with destination.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerows([header, *rows])
        with destination.open(encoding="utf-8", newline="") as stream:
            if list(csv.reader(stream)) != [header, *rows]:
                raise ValueError(f"CSV round-trip failed for {filename}")
        print(f"{filename}: {len(rows)} rows")


if __name__ == "__main__":
    main()
