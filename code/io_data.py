#!/usr/bin/env python3
"""Parse the ten official xlsb attachments into compressed NumPy caches.

The cache layout is documented in common.load_heat.  This script is invoked by
run_all.py only when results/cache is empty.
"""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pyxlsb

from common import CACHE, ROOT, ensure_dirs

DATA = ROOT / "problem" / "Data"


def heat_name(path: str) -> str:
    m = re.search(r"Heat No\.\s*([0-9A-Za-z]+)", os.path.basename(path))
    if not m:
        raise ValueError(path)
    return m.group(1)


def parse(path: str) -> dict:
    with pyxlsb.open_workbook(path) as wb:
        with wb.get_sheet(1) as sh:
            rows = sh.rows()
            header = [c.v for c in next(rows)]
            wl = np.asarray(header[1:2048], dtype=np.float32)
            data = []
            for row in rows:
                data.append([c.v if c.v is not None else np.nan for c in row])
    A = np.asarray(data, dtype=np.float64)
    return {"wl": wl, "X": A[:, 1:2048].astype(np.float32),
            "seq": A[:, 0], "cum": A[:, 2048],
            "co2": A[:, 2049], "co": A[:, 2050]}


def main() -> None:
    ensure_dirs()
    files = sorted(DATA.glob("*.xlsb"),
                   key=lambda p: int(re.search(r"Attachment\s+(\d+)",
                                               p.name).group(1)))
    meta = []
    for path in files:
        name = heat_name(str(path))
        d = parse(str(path))
        np.savez_compressed(CACHE / f"{name}.npz", **d)
        meta.append({"name": name, "n": int(len(d["X"])),
                     "wavelength_start": float(d["wl"][0]),
                     "wavelength_end": float(d["wl"][-1]),
                     "co2_max": float(np.nanmax(d["co2"])),
                     "co_max": float(np.nanmax(d["co"]))})
        print(name, meta[-1], flush=True)
    with open(CACHE / "meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)


if __name__ == "__main__":
    main()
