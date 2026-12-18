"""Held-out accuracy with round 4 added, and the resonant-atom check on every held-out PB library (2026-12-18).

EXPLORATORY (post-hoc, after round 4 was scored in issue #65), not pre-registered. Registered numbers only.

Rows: heldout_split.held_out() (#57 + #62 + #63 T1, n 20) plus the six round-4 spans (#65; registered
predict4.txt via test_round4.registered(), RCWA from out/round4-B13, window [0.90, 1.10]) -> n 26.

Resonance check (the round-3 readout found each PB T1 failure set by one span-top atom with a high
linear-phase-fit RMS): for every held-out PB library, among atoms with amp >= 0.30, list the largest
fit_rms_rad, the fit_rms_rad of the atom with the largest group delay (the span top), and the span with
atoms of fit RMS > 0.45 rad dropped (span_rms_cut_fs, already in the library file).

    python research/r1/model/heldout_r4.py > research/r1/model/heldout_r4.txt
"""
import contextlib
import datetime
import io
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
with contextlib.redirect_stdout(io.StringIO()):
    import heldout_split as HSP  # noqa: E402
import test_round4 as T4  # noqa: E402

OUT = HSP.OUT
REPO = OUT.parent.parent.parent


def rows():
    rs = HSP.held_out()
    reg = T4.registered()
    for i, stem in T4.STEM.items():
        f = OUT / "round4-B13" / f"{stem}.json"
        d = HSP.lib(f)
        assert d["n_band"] == 13
        r = dict(id=i, round="#65", src=str(f.relative_to(REPO)), lib=stem, mech=d["kind"], pred=reg[i],
                 rcwa=d["curve"][0]["span_fs"])
        r["ratio"] = r["pred"] / r["rcwa"]
        r["win"] = f"[{T4.LO:.2f}, {T4.HI:.2f}]"
        r["pass"] = T4.LO <= r["ratio"] <= T4.HI
        rs.append(r)
    for r in rs:
        d = HSP.lib(REPO / r["src"])
        at = [a for a in d["atoms"] if a["amp"] >= 0.30]
        top = max(at, key=lambda a: a["gd_fs"])
        r["fit_max"] = max(a["fit_rms_rad"] for a in at)
        r["fit_top"] = top["fit_rms_rad"]
        r["cut"] = d["curve"][0]["span_rms_cut_fs"]
    return rs


def main():
    rs = rows()
    rng = np.random.default_rng(HSP.SEED)
    print("EXPLORATORY (post-hoc, after round 4 was scored, issue #65), not pre-registered.")
    print(f"Run {datetime.date.today().isoformat()}. Script research/r1/model/heldout_r4.py "
          "(imports heldout_split.held_out/summary, test_round4.registered).")
    print(f"Bootstrap: {HSP.NB} resamples, seed {HSP.SEED}.")
    print()
    print("(1) Held-out subsets, registered span predictions #57 + #62 + #63 T1 + #65 (RCWA 13 band points)")
    for lab, f in (("all held-out", lambda r: True),
                   ("non-PB", lambda r: r["mech"] != "pb"),
                   ("PB (#62 + #63 + #65)", lambda r: r["mech"] == "pb"),
                   ("PB #62 + #63 (as heldout_split)", lambda r: r["mech"] == "pb" and r["round"] != "#65"),
                   ("PB #65", lambda r: r["round"] == "#65")):
        s = [r for r in rs if f(r)]
        HSP.summary(lab, np.array([r["pred"] for r in s]), np.array([r["rcwa"] for r in s]),
                    np.array([r["pass"] for r in s]), rng)
    print()
    print("(2) Held-out PB libraries: span-top atom and largest phase-fit RMS (amp >= 0.30)")
    print(f"{'id':6s} {'round':5s} {'library':34s} {'pred':>5s} {'RCWA':>5s} {'ratio':>6s} {'pass':4s} "
          f"{'fit_top':>7s} {'fit_max':>7s} {'cut span':>8s} {'pred/cut':>8s}")
    pb = [r for r in rs if r["mech"] == "pb"]
    for r in pb:
        print(f"{r['id']:6s} {r['round']:5s} {r['lib']:34s} {r['pred']:5.2f} {r['rcwa']:5.2f} {r['ratio']:6.3f} "
              f"{'PASS' if r['pass'] else 'FAIL':4s} {r['fit_top']:7.2f} {r['fit_max']:7.2f} {r['cut']:8.2f} "
              f"{r['pred'] / r['cut']:8.3f}")
    hi = [r for r in pb if r["fit_max"] > 0.45]
    lo = [r for r in pb if r["fit_max"] <= 0.45]
    print()
    for lab, s in (("PB, some atom fit RMS > 0.45 rad", hi), ("PB, all atoms fit RMS <= 0.45 rad", lo)):
        if s:
            HSP.summary(lab, np.array([r["pred"] for r in s]), np.array([r["rcwa"] for r in s]),
                        np.array([r["pass"] for r in s]), rng)
    return 0


if __name__ == "__main__":
    sys.exit(main())
