"""Fine fill grid (0.10..0.90, step 0.05) of fundamental Bloch-mode n_eff(lambda):
pillars (square/circle) for 3 materials x P in {0.20,0.25,0.30} (tests B, C), and
holes (square/circle air holes in a film), rings, crosses for TiO2 and GaN at
their R1 periods (test A). Cached to grid_cache_M6.json."""
import json
from multiprocessing import Pool
import modes
M = 6
LAMS = modes.band()
def job(a):
    mat, P, shape, f, hole = a
    res = []
    for l in LAMS:
        e = modes.eps_of(mat, l)
        ep, eb = (1 + 0j, e) if hole else (e, 1 + 0j)
        ms = modes.modes(ep, eb, shape, f, f, P, l, M)
        sx = [m for m in ms if m[1] >= 0.02]
        res.append(sx[0][0] if sx else 1.0)
    return f"{mat}|{P:.2f}|{'hole-' if hole else ''}{shape}|{f:.4f}", res
if __name__ == "__main__":
    fills = [round(0.10 + 0.05 * i, 4) for i in range(17)]
    jobs = [(m, P, s, f, False) for m in ("tio2", "si3n4", "gan") for P in (0.20, 0.25, 0.30)
            for s in ("rect", "ellipse") for f in fills]
    jobs += [(m, P, s, f, True) for m, P in (("tio2", 0.30), ("gan", 0.25))
             for s in ("rect", "ellipse") for f in fills]
    jobs += [(m, P, s, f, False) for m, P in (("tio2", 0.30), ("gan", 0.25))
             for s in ("ring", "cross") for f in fills]
    out = {}
    with Pool(8) as pool:
        for k, v in pool.imap_unordered(job, jobs):
            out[k] = v
    json.dump(out, open("grid_cache_M6.json", "w"))
    print("done", len(out))
