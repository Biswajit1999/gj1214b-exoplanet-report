#!/usr/bin/env python3
"""Where does the published nightside flux lose a positive lower bound?

Use tabulated median and lower error of nightside planet/star flux; compute lower bound, retaining negative values rather than clipping. Compare with the dayside flux per bin.
Boundary: Intervals are marginal reported uncertainties. Ratios are descriptive, not temperature ratios or bolometric redistribution estimates.

Run from any directory: python research/rd_20270101.py
Prints JSON; requires only the Python standard library.
"""
import csv
import hashlib
import io
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "data/miri_phasecurve_spectral_results.txt"
EXPECTED_GIT_BLOB = "0d0308715c835cc4aacd5fd456336222fecb33cd"
payload = (ROOT / SOURCE).read_bytes()
blob = hashlib.sha1(f"blob {len(payload)}\0".encode() + payload).hexdigest()
if blob != EXPECTED_GIT_BLOB:
    raise SystemExit(f"Input revision mismatch: {blob} != {EXPECTED_GIT_BLOB}")
raw = payload.decode("utf-8-sig")

def read_csv():
    return list(csv.DictReader(io.StringIO(raw)))

def read_json():
    return json.loads(raw)

rows=[]
for line in raw.splitlines():
    if not line.strip() or line.lstrip().startswith("#"): continue
    a=list(map(float,line.split()))
    assert len(a)==18
    rows.append(a)
out=[]
for a in rows:
    lo=a[14]-a[15]
    out.append([round((a[0]+a[1])/2,3),round(a[14]*1e6,2),round(lo*1e6,2),round(a[14]/a[8],3),"yes" if lo>0 else "no"])
headline=f"{sum(r[-1]=='no' for r in out)} of {len(out)} wavelength bins have a non-positive lower nightside flux bound."

columns = ["Wavelength midpoint (µm)","Nightside flux (ppm)","Lower bound (ppm)","Night/day flux ratio","Positive lower bound"]
assert out and all(len(r) == len(columns) for r in out)
result = {
    "input": SOURCE,
    "input_git_blob": blob,
    "input_sha256": hashlib.sha256(payload).hexdigest(),
    "question": "Where does the published nightside flux lose a positive lower bound?",
    "method": "Use tabulated median and lower error of nightside planet/star flux; compute lower bound, retaining negative values rather than clipping. Compare with the dayside flux per bin.",
    "headline": headline,
    "columns": columns,
    "rows": out,
    "boundary": "Intervals are marginal reported uncertainties. Ratios are descriptive, not temperature ratios or bolometric redistribution estimates.",
}
print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
