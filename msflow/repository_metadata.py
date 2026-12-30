"""Read explicit file assignments in PRIDE sample sheets and design tables."""
import csv
import io
import re
import zipfile


def candidate(name, category):
    return (bool(re.search(r"\.(csv|tsv|txt|xlsx)$", name, re.I)) and
            (category.casefold() in {"metadata", "experiment design", "experimental design"} or
             bool(re.search(r"meta[ _-]?data|sample|design|annotation|mapping|manifest|file[ _-]?list|sdrf",
                            name, re.I))))


MAX_CELLS, MAX_COLUMNS, MAX_TEXT = 1_000_000, 500, 16_000_000
MAX_VALUE = 300    # characters kept of one cell: a file name or a label


def sheets(name, data):
    if not name.lower().endswith(".xlsx"):
        yield name, data.decode("utf-8-sig")
        return
    import openpyxl
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        if sum(entry.file_size for entry in archive.infolist()) > 64_000_000:
            raise ValueError("Expanded workbook exceeds 64 MB")
    book = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True, keep_links=False)
    try:
        cells = text = 0    # counted as read, over the whole workbook: a sheet's declared size is not to be trusted
        for sheet in book:
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t")
            for row in sheet.iter_rows(max_col=MAX_COLUMNS, values_only=True):
                cells += max(len(row), 1)
                text += sum(len(v) if isinstance(v, str) else 32 for v in row if v is not None)
                if cells > MAX_CELLS or text > MAX_TEXT:     # before the row is kept
                    raise ValueError("Workbook exceeds one million cells or 16 MB of text")
                writer.writerow(row)
            yield f"{name} [{sheet.title}]", buf.getvalue()
    finally:
        book.close()


def parse(text, source):
    first = text.lstrip("\ufeff").partition("\n")[0]
    delim = max(("\t", ",", ";"), key=first.count)
    reader = csv.reader(io.StringIO(text.lstrip("\ufeff")), delimiter=delim)
    headers = [re.sub("[^a-z0-9]", "", h.lower()) for h in next(reader, [])]
    aliases = {
        "file": "rawfile rawfilename datafile datafilename filename file msfile mzmlfile",
        "condition": "condition experimentalcondition treatment samplegroup group phenotype genotype disease",
        "species": "species organism scientificname",
        "sample": "sample samplename sampleid sourcename",
        "experiment": "experiment experimentid experimentname",
        "channel": "channel label reporterchannel",
    }
    columns = {field: next((headers.index(h) for h in options.split() if h in headers), None)
               for field, options in aliases.items()}
    if columns["file"] is None or all(columns[f] is None for f in ("condition", "species", "experiment")):
        raise ValueError("No explicit filename and assignment columns")
    for cells in reader:
        row = {}
        for field, i in columns.items():
            value = cells[i].strip()[:MAX_VALUE] if i is not None and i < len(cells) else ""
            row[field] = "" if value.lower() in {"na", "n/a", "unknown", "not available", "not applicable", "-"} else value
        if row["file"]:
            yield {**row, "evidence": f"{source} row {reader.line_num}"}
