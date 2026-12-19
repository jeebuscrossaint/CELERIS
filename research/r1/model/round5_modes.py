"""Bloch-mode n_eff cache for the round-5 period ladder (TiO2 and Si3N4 at P 220 and 280 nm; not in
neff_cache_M6.json or neff_cache_round4_M6.json). Copied from round4_modes.py; only COMBOS and the file
name changed. P 220/280 (not 225/275) so the cache key's P:.2f is exact. Uses run_modes.job and run_modes.fills UNCHANGED (model code as registered in r1-prereg-v1);
writes a SEPARATE file, neff_cache_round5_M6.json, so the registered cache is never modified.
predict5.py merges it into analyze.cache at run time. Rectangles only (the PB free set uses rect).

    NPROC=6 nice python research/r1/model/round5_modes.py
"""
import json
import os
from multiprocessing import Pool
from pathlib import Path

import run_modes as R

HERE = Path(__file__).resolve().parent
OUT = HERE / "neff_cache_round5_M6.json"
COMBOS = [("tio2", 0.22), ("tio2", 0.28), ("si3n4", 0.22), ("si3n4", 0.28)]

if __name__ == "__main__":
    assert R.M == 6
    cache = json.loads(OUT.read_text()) if OUT.exists() else {}
    jobs = []
    for mat, P in COMBOS:
        fs = R.fills(P)
        for i, fx in enumerate(fs):
            for fy in fs[i:]:
                jobs.append((mat, P, "rect", fx, fy))
    jobs = [j for j in jobs if f"{j[0]}|{j[1]:.2f}|{j[2]}|{j[3]:.6f}|{j[4]:.6f}" not in cache]
    print(len(jobs), "jobs", flush=True)
    with Pool(int(os.environ.get("NPROC", "4"))) as pool:
        for k, (key, res) in enumerate(pool.imap_unordered(R.job, jobs)):
            cache[key] = res
            if k % 20 == 0:
                OUT.write_text(json.dumps(cache))
                print(k, key, flush=True)
    OUT.write_text(json.dumps(cache))
    print("done", len(cache))
