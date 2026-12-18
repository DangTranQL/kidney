"""One-off converter: Braun 2020 CheckMate supplementary .xlsx -> CSV.

Supplementary Table S4 is a 111 MB workbook with four sheets; re-reading it on every run
costs minutes, so it is converted once and the CSVs are cached next to the source.

Usage (paths are passed as arguments; run from src/ or the project root, never from inside
the data directory):

    python -I xlsx2csv.py <workbook.xlsx> <outdir> [--skiprows N]

Every sheet carries a one-line title above the real header, hence --skiprows 1.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


def convert(src: Path, outdir: Path, skiprows: int = 1) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    sheets = pd.read_excel(src, sheet_name=None, engine="calamine", skiprows=skiprows)
    for name, df in sheets.items():
        path = outdir / f"{name}.csv"
        df.to_csv(path, index=False)
        print(f"  {name:18s} {df.shape[0]:6d} x {df.shape[1]:4d}  -> {path}")


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("src", type=Path)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--skiprows", type=int, default=1)
    a = ap.parse_args(argv)
    print(f"converting {a.src.name}")
    convert(a.src, a.outdir, a.skiprows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
