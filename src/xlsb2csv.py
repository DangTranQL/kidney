import sys, csv, os
from pyxlsb import open_workbook
src, outdir = sys.argv[1], sys.argv[2]
want = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else None
os.makedirs(outdir, exist_ok=True)
with open_workbook(src) as wb:
    for i, name in enumerate(wb.sheets, start=1):
        if want and i not in want: continue
        safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in name)
        path = os.path.join(outdir, f"{safe}.csv")
        n = 0
        with wb.get_sheet(i) as sh, open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            for row in sh.rows():
                w.writerow(["" if c.v is None else c.v for c in row])
                n += 1
        print(f"{i}\t{name}\t{n} rows\t{path}", flush=True)
