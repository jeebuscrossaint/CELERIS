"""Compute fundamental x/y-pol Bloch-mode n_eff(lambda) for every atom geometry in the
R1 libraries (5 material/period combos). Cached to neff_cache.json. Single-threaded BLAS,
small process pool, niced: another job may be benchmarking on this machine."""
import json, math, os, sys
from multiprocessing import Pool
import numpy as np
import modes

M = int(os.environ.get("MODES_M", "6"))
LAMS = modes.band()
COMBOS = [("tio2", 0.30), ("si3n4", 0.30), ("gan", 0.25), ("tio2", 0.25), ("gan", 0.30)]

def fills(P):
    fmin, fmax = 0.06 / P, 1 - 0.06 / P
    return [fmin + (fmax - fmin) * i / 11 for i in range(12)]

def job(args):
    mat, P, shape, fx, fy = args
    res = []
    for l in LAMS:
        ms = modes.modes(modes.eps_of(mat, l), 1 + 0j, shape, fx, fy, P, l, M)
        sx = [m for m in ms if m[1] >= 0.02]; sy = [m for m in ms if m[2] >= 0.02]
        res.append(dict(lam=l, nx=sx[0][0] if sx else 1.0, ny=sy[0][0] if sy else 1.0,
                        nmx=len(sx), nmy=len(sy),
                        top=[(round(m[0], 5), round(m[1], 4), round(m[2], 4)) for m in ms[:6]]))
    return (f"{mat}|{P:.2f}|{shape}|{fx:.6f}|{fy:.6f}", res)

if __name__ == "__main__":
    out = f"neff_cache_M{M}.json"
    cache = json.load(open(out)) if os.path.exists(out) else {}
    jobs = []
    for mat, P in COMBOS:
        fs = fills(P)
        for i, fx in enumerate(fs):
            jobs.append((mat, P, "ellipse", fx, fx))
            for fy in fs[i:]:
                jobs.append((mat, P, "rect", fx, fy))
    jobs = [j for j in jobs if f"{j[0]}|{j[1]:.2f}|{j[2]}|{j[3]:.6f}|{j[4]:.6f}" not in cache]
    print(len(jobs), "jobs", flush=True)
    with Pool(int(os.environ.get("NPROC", "4"))) as pool:
        for k, (key, res) in enumerate(pool.imap_unordered(job, jobs)):
            cache[key] = res
            if k % 20 == 0:
                json.dump(cache, open(out, "w")); print(k, key, flush=True)
    json.dump(cache, open(out, "w"))
    print("done")
