"""Spearman rank correlation of achromatic D_S with span for the GaN and Si3N4 propagation-phase
libraries (freeze item 4). Average ranks for ties (D_S sits on a 2 um grid, so ties are common).
Added 2026-12-17 after the audit: the freeze's '0.45 / 0.75' came from tie-broken (argsort) ranks
over all sets; with proper average ranks the numbers are below."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ds_b13 import rows, ds  # noqa: E402


def avg_rank(v):
    v = np.asarray(v, float)
    order = np.argsort(v, kind="stable")
    r = np.empty(len(v))
    r[order] = np.arange(len(v), dtype=float)
    for x in np.unique(v):
        m = v == x
        r[m] = r[m].mean()
    return r


def spearman(a, b):
    return float(np.corrcoef(avg_rank(a), avg_rank(b))[0, 1])


R = rows()
for sets, lab in ((("full",), "6 full heights"), (("full", "control", "round2m6", "round2m10"), "with control + round 2")):
    for mat in ("gan", "si3n4"):
        x = [(d["span_fs"], ds(d, "achromat")) for d in R
             if d["kind"] == "prop" and d["material"] == mat and d["_set"] in sets]
        a, b = zip(*x)
        print(f"{mat:6s} {lab:24s} n {len(x)}  Spearman(span, D_S,ach) {spearman(a, b):+.2f}  "
              f"D_S {min(b):.0f}-{max(b):.0f} um")
