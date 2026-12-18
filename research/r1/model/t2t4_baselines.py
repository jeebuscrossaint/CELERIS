"""Baselines for the #63 aperture tests T2 and T4 under the registered windows (mock review #4, M3; 2026-12-18).

EXPLORATORY (post-hoc, mock review #4), not pre-registered. Reads only stored results; no RCWA solve.

Registered (predict3.py / test_round3.py, tag r1-prereg-v3):
  chain   tau_req(D_pred) = span + tau_tol, D_pred = d_of_tau(span + tau_tol, f) floored to the 2 um grid
          (ds_model.d_of_tau: D = 2 f sqrt((1 + c tau / f)^2 - 1); paraxial limit D = sqrt(8 f c tau))
  T2      PB at f = 64.67 um (predict3.F), span = MODEL span (registered), tau_tol = tau_req(20 um, f) fixed from
          the 22 dev PB libraries (standard-picker D_S = 20 um in all 22). Pass |D_S - D_pred| <= 4 um
          (test_round3.DWIN), D_S = achromat d_s_contig_um, out/coverage-round3m6-B13.
  T4      22 dev PB libraries at f/2 (focal_um / 2), span = the library's own 13-point RCWA span (NOT the
          model span), tau_tol = tau_req(own standard D_S at f, f). Same window. Success: >= 80 % of the 20
          not-flagged libraries pass. D_S from out/coverage-{full,control,round2m6}-B13-f0.5.

Alternative predictors scored under the SAME windows:
  (a) constant D: median achromat D_S of the 22 dev PB libraries at that focal length. For T4 that median is
      taken over the very f/2 results being predicted (in-sample); an a-priori variant (a') uses the median
      dev-PB D_S at f divided by sqrt(2), floored to the grid.
  (b) bulk chain: span = H (n_g,bulk - 1)/c (heldout_stats.bulk, Khalilian) through the same chain.
  (c) a*H chain: span = a(material, pb) * H, a fitted on the 36 dev libraries (heldout_stats.AH, as
      oos_baselines.py), through the same chain. In-sample for the 18 'full' PB libraries of T4.
  (d) the registered chain, reproduced; its D_pred and verdicts must equal predict3.txt / test_round3.txt.
  (d') T4 only: the chain fed with the MODEL span (BLOCHf for full/control, the registered #62 span for the
      two round-2 libraries) instead of the RCWA span.
  (e) T4 only: naive D_S(f)/sqrt(2) floored to the grid (test_round3.py's unscored baseline).
Span tolerance: for each library, the range of span values (fs) for which the chain's floored D_pred stays
within 4 um of the measured D_S (scan step 0.001 fs).

    python research/r1/model/t2t4_baselines.py > research/r1/model/t2t4_baselines.txt
"""
import contextlib
import datetime
import io
import json
import math
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
sys.path.insert(0, str(HERE))
with contextlib.redirect_stdout(io.StringIO()):  # heldout_stats prints its own report at import
    import heldout_stats as HS  # noqa: E402
import analyze as A  # noqa: E402
import g1_baselines as G  # noqa: E402
import predict3 as P3  # noqa: E402
import test_round2 as T2R  # noqa: E402
import test_round3 as T3  # noqa: E402
from ds_b13 import rows as cov_rows, ds  # noqa: E402
from ds_model import tau_req, d_of_tau, C  # noqa: E402

F = P3.F
DWIN = T3.DWIN
REPO = HERE.parent.parent.parent


def grid(D):
    return 2 * math.floor(D / 2)


def chain(span, tol, f):
    return grid(d_of_tau(span + tol, f))


def passes(D_pred, D_S):
    return D_S is not None and abs(D_S - D_pred) <= DWIN


def span_window(D_S, tol, f, lo=-5.0, hi=25.0, step=0.001):
    """[min, max] span (fs) with |D_S - chain(span)| <= DWIN (chain is monotonic in span)."""
    ok = []
    for s in np.arange(lo, hi, step):
        s = float(s)
        if s + tol > 0 and passes(chain(s, tol, f), D_S):
            ok.append(s)
    return (min(ok), max(ok)) if ok else (float("nan"), float("nan"))


def lib_json(f):
    return json.loads(Path(f).read_text())


def main():
    print("EXPLORATORY (post-hoc, mock review #4), not pre-registered.")
    print(f"Run {datetime.date.today().isoformat()}. Script research/r1/model/t2t4_baselines.py.")
    print("Source files read:")
    print("  research/r1/model/predict3.txt (via test_round3.registered()), predict3.py (F), test_round3.py (STEM, DWIN),")
    print("  ds_model.py (tau_req, d_of_tau), ds_b13.py (rows, ds), heldout_stats.py (bulk, AH), g1_baselines.py +")
    print("  analyze.py (BLOCHf), test_round2.py (PRED), resonance_flag.txt (T4 flags, via predict3.txt)")
    r3, t4 = T3.registered()
    t2ids = [i for i in T3.STEM if r3[i]["kind"] == "pb"]
    for i in t2ids:
        cfg, stem = T3.STEM[i]
        print(f"  research/r1/out/{cfg}-B13/{stem}.json")
        print(f"  research/r1/out/coverage-{cfg}-B13/{stem}.json")
    print("  research/r1/out/coverage-{full,control,round2m6}-B13/pb-*.json (+ coverage-full-M10-B13 via ds_b13)")
    print("  research/r1/out/coverage-{full,control,round2m6}-B13-f0.5/pb-*.json")
    print("  research/r1/out/{full,control,full-M10}-B13/*.json (BLOCHf, a*H fit)")
    print()

    tol0 = tau_req(20.0, F)
    print("The chain (ds_model.py):  c tau_req(D) = sqrt((D/2)^2 + f^2) - f   =>   D = 2 f sqrt((1 + c tau / f)^2 - 1)")
    print("  paraxial (c tau << f):  D = sqrt(8 f c tau),  tau = span + tau_tol   (the known D ~ sqrt(delta tau) relation;")
    print("  the only addition is the additive tolerance tau_tol).")
    print(f"  c = {C} um/fs; f = {F} um (predict3.F);  tau_tol = tau_req(20 um, f) = {tol0:.4f} fs")
    print("  origin (predict3.py docstring + main): every one of the 22 dev PB libraries has standard-picker")
    print("  (gd_weight 0) D_S = 20 um at f, so the delay a Strehl-0.8 design tolerates with no delay engineering")
    print("  is tau_req(20 um, f). Check from the coverage files:")
    cov = cov_rows()
    devpb = [d for d in cov if d["kind"] == "pb"]
    std = sorted({ds(d, "standard") for d in devpb})
    print(f"    dev PB libraries {len(devpb)}; distinct standard D_S at f: {std}")
    for sp in (4.0, 6.0):
        ex, pa = d_of_tau(sp + tol0, F), math.sqrt(8 * F * C * (sp + tol0))
        print(f"    span {sp:.1f} fs: exact D {ex:.2f} um, paraxial {pa:.2f} um (diff {pa - ex:+.2f})")
    print()

    # ---------------- T2 ----------------
    dsf = np.array([ds(d, "achromat") for d in devpb])
    constD = float(np.median(dsf))
    print("T2: PB aperture at f, a priori (4 round-3 PB libraries)")
    print(f"  constant D (a) = median achromat D_S of the {len(devpb)} dev PB libraries at f = {constD:.1f} um "
          f"(grid {grid(constD)}); dev D_S range {dsf.min():.0f}-{dsf.max():.0f} um")
    hdr = (f"  {'id':5s} {'library':32s} {'D_S':>5s} {'stdDS':>5s} | {'span_m':>6s} {'chain':>5s} {'reg':>4s} {'ok':>4s} | "
           f"{'const':>5s} {'ok':>4s} | {'bulk':>5s} {'chain':>5s} {'ok':>4s} | {'a*H':>5s} {'chain':>5s} {'ok':>4s} | "
           f"{'RCWA':>5s} {'chain':>5s} {'ok':>4s} | span tolerance (fs)")
    print(hdr)
    score = dict(reg=0, const=0, constg=0, bulk=0, aH=0, rcwa=0)
    reprod = True
    t2rows = []
    for i in t2ids:
        cfg, stem = T3.STEM[i]
        lib = lib_json(OUT / f"{cfg}-B13" / f"{stem}.json")
        cv = lib_json(OUT / f"coverage-{cfg}-B13" / f"{stem}.json")
        D_S, sDS = cv["designs"]["achromat"]["d_s_contig_um"], cv["designs"]["standard"]["d_s_contig_um"]
        mat, H = lib["material"], lib["height_um"]
        sm = r3[i]["span"]
        g = chain(sm, tol0, F)
        reprod &= (g == r3[i]["d_pred"])
        sb, sa, sr = HS.bulk(mat, H), HS.AH[(mat, "pb")] * H, lib["curve"][0]["span_fs"]
        gb, ga, gr = chain(sb, tol0, F), chain(sa, tol0, F), chain(sr, tol0, F)
        ok = dict(reg=passes(g, D_S), const=passes(constD, D_S), constg=passes(grid(constD), D_S),
                  bulk=passes(gb, D_S), aH=passes(ga, D_S), rcwa=passes(gr, D_S))
        for k in score:
            score[k] += ok[k]
        lo, hi = span_window(D_S, tol0, F)
        t2rows.append((lo, hi, sm, sr))
        P = lambda b: "PASS" if b else "FAIL"  # noqa: E731
        print(f"  {i:5s} {stem:32s} {D_S:5.1f} {sDS:5.0f} | {sm:6.2f} {g:5d} {r3[i]['d_pred']:4.0f} {P(ok['reg'])} | "
              f"{constD:5.1f} {P(ok['const'])} | {sb:5.2f} {gb:5d} {P(ok['bulk'])} | {sa:5.2f} {ga:5d} {P(ok['aH'])} | "
              f"{sr:5.2f} {gr:5d} {P(ok['rcwa'])} | [{lo:.2f}, {hi:.2f}]  model {lo - sm:+.2f}/{hi - sm:+.2f}, "
              f"RCWA {lo - sr:+.2f}/{hi - sr:+.2f}")
    n = len(t2ids)
    print(f"  T2 scores (pass |D_S - D_pred| <= {DWIN:.0f} um):  registered chain {score['reg']}/{n}  "
          f"(reproduces predict3 D_pred: {'YES' if reprod else 'NO'}; test_round3.txt: 4/4)")
    print(f"    (a) constant {constD:.1f} um {score['const']}/{n} (grid {grid(constD)}: {score['constg']}/{n});  "
          f"(b) bulk chain {score['bulk']}/{n};  (c) a*H chain {score['aH']}/{n};  chain with RCWA span {score['rcwa']}/{n}")
    Ds = [lib_json(OUT / f"coverage-{T3.STEM[i][0]}-B13" / f"{T3.STEM[i][1]}.json")["designs"]["achromat"]["d_s_contig_um"]
          for i in t2ids]
    print(f"    any constant D in [{max(Ds) - DWIN:.0f}, {min(Ds) + DWIN:.0f}] um passes all {n} (measured D_S {Ds})")
    w = [hi - lo for lo, hi, _, _ in t2rows]
    print(f"    span tolerance width {min(w):.2f}-{max(w):.2f} fs (median {np.median(w):.2f}); "
          f"dD/dspan at the T2 points (paraxial D/(2 tau)): "
          + ", ".join(f"{d_of_tau(sm + tol0, F) / (2 * (sm + tol0)):.2f}" for _, _, sm, _ in t2rows) + " um/fs")
    print()

    # ---------------- T4 ----------------
    with tempfile.TemporaryDirectory() as t:  # same 13-point view as heldout_stats.py, control included
        for a in ("full", "full-M10", "control", "pw", "shapes"):
            (Path(t) / a).symlink_to(OUT / f"{a}-B13")
        A.OUT = Path(t)
        recs = {(r["cfg"], r["kind"], r["mat"], r["sub"], round(r["H"], 3)): r for r in G.records()}
    covk = {(d["_set"], d["_name"]): d for d in cov}
    r2span = {stem: ps for _, (dname, stem, ps) in T2R.PRED.items()}
    half = []
    for row in t4:
        d = covk[(row["set"], row["stem"])]
        h = lib_json(OUT / f"coverage-{row['set']}-B13-f0.5" / f"{row['stem']}.json")
        half.append((row, d, h["designs"]["achromat"]["d_s_contig_um"], h["focal_um"]))
    dsh = np.array([x[2] for x in half], dtype=float)
    constH = float(np.median(dsh))
    constA = grid(float(np.median(dsf)) / math.sqrt(2))
    print("T4: PB aperture at f/2 on the 22 dev PB libraries (registered chain uses each library's RCWA span)")
    print(f"  (a) constant D = median achromat D_S at f/2 over the same 22 = {constH:.1f} um (IN-SAMPLE: the data "
          f"being predicted)")
    print(f"  (a') a-priori constant = grid(median D_S(f) / sqrt 2) = grid({np.median(dsf):.1f} / 1.414) = {constA} um")
    print(f"  {'library':40s} {'flag':4s} {'D_S':>5s} | {'reg':>4s} {'chk':>3s} {'ok':>4s} | {'cst':>4s} {'cA':>4s} | "
          f"{'bulk':>4s} | {'a*H':>4s} | {'mdl':>4s} | {'nv':>4s} | span tol (fs) vs RCWA span")
    keys = ("reg", "const", "constA", "bulk", "aH", "model", "naive")
    sc_all = {k: 0 for k in keys}; sc_nf = {k: 0 for k in keys}
    reprod4 = True
    wid = []
    for row, d, D_S, fh in half:
        f = d["focal_um"]
        tol = tau_req(ds(d, "standard"), f)
        mat, H = d["material"], d["height_um"]
        g = chain(d["span_fs"], tol, f / 2)
        reprod4 &= (g == row["d_pred"])
        if row["set"] == "round2m6":
            sm = r2span[row["stem"]]
        else:
            sm = recs[(row["set"], "pb", mat, d["substrate"], round(H, 3))]["BLOCHf"]
        pred = dict(reg=g, const=constH, constA=constA, bulk=chain(HS.bulk(mat, H), tol, f / 2),
                    aH=chain(HS.AH[(mat, "pb")] * H, tol, f / 2), model=chain(sm, tol, f / 2),
                    naive=2 * int(ds(d, "achromat") / 2 ** 0.5 / 2))
        ok = {k: passes(v, D_S) for k, v in pred.items()}
        for k in keys:
            sc_all[k] += ok[k]
            if not row["flag"]:
                sc_nf[k] += ok[k]
        lo, hi = span_window(D_S, tol, f / 2)
        wid.append(hi - lo)
        m = lambda k: f"{pred[k]:4.0f}{'' if ok[k] else '*'}"  # noqa: E731
        print(f"  {row['set'][:1]}:{row['stem']:38s} {'FLAG' if row['flag'] else '':4s} {D_S:5.1f} | {m('reg')} "
              f"{'ok' if g == row['d_pred'] else 'NO':>3s} {'PASS' if ok['reg'] else 'FAIL'} | {m('const')} {m('constA')} | "
              f"{m('bulk')} | {m('aH')} | {m('model')} | {m('naive')} | [{lo:.2f}, {hi:.2f}] "
              f"({lo - d['span_fs']:+.2f}/{hi - d['span_fs']:+.2f})")
    print("  (* = outside the 4 um window)")
    print(f"  registered chain reproduces predict3 D_pred: {'YES' if reprod4 else 'NO'} (test_round3.txt: 19/20 not "
          f"flagged, 19/22 all)")
    nf = sum(not r["flag"] for r, *_ in half)
    lab = {"reg": "(d) registered chain (RCWA span)", "const": f"(a) constant {constH:.0f} um (in-sample)",
           "constA": f"(a') constant {constA} um (a priori)", "bulk": "(b) bulk chain", "aH": "(c) a*H chain",
           "model": "(d') chain with MODEL span", "naive": "(e) naive D_S(f)/sqrt2"}
    for k in keys:
        print(f"    {lab[k]:36s} not flagged {sc_nf[k]:2d}/{nf}  ({'SUCCESS' if sc_nf[k] >= 0.8 * nf else 'FAIL'} "
              f"at >= 80 %)   all {sc_all[k]:2d}/{len(half)}")
    print(f"  span tolerance width at f/2: {min(wid):.2f}-{max(wid):.2f} fs (median {np.median(wid):.2f})")


if __name__ == "__main__":
    main()
