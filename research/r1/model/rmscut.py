"""Span when atoms whose phase is not linear in omega are excluded.
CELERIS keeps atoms with fit RMS <= 0.8 rad (prop) / 1.0 rad (PB). A Marechal-level
(S>=0.8) wavefront error is ~0.45 rad RMS, so an atom with a larger residual about its
linear fit cannot act as a pure delay element by itself."""
import json
from pathlib import Path
OUT = Path("/home/amarnath/Projects/CELERIS/research/r1/out")
print(f"{'library':34s} {'span':>6s} {'<=0.45':>7s} {'<=0.25':>7s} {'<=0.10':>7s}  maxrms")
for p in sorted((OUT/"full").glob("*.json")):
    d = json.load(open(p))
    if d["kind"] == "prop" and d["material"] == "tio2":
        d = json.load(open(OUT/"full-M10"/p.name))
    a = [x for x in d["atoms"] if x["amp"] >= 0.30]
    def sp(c):
        g = [x["gd_fs"] for x in a if x["fit_rms_rad"] <= c]
        return max(g) - min(g) if len(g) > 1 else float("nan")
    print(f"{p.stem:34s} {sp(9):6.2f} {sp(0.45):7.2f} {sp(0.25):7.2f} {sp(0.10):7.2f}  {max(x['fit_rms_rad'] for x in a):.2f}")
