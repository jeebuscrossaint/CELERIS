#!/usr/bin/env python3
"""R1 paper tables (mock review #4): Table 1 = every registered prediction, Table 2 = span estimators.

    python research/r1/tables.py

Writes research/r1/out/tables/ (gitignored, like out/figs):
  table1_registered.tex / .md   every registered prediction with its verdict: #57 (tag r1-prereg-v1) span
                                items and qualitative tests, #62 (r1-prereg-v2) R2-* and the substrate test,
                                #63 (r1-prereg-v3) T1 R3-* spans and T2 PB apertures, T3 and T4 as one row
                                each, #65 (r1-prereg-v4) R4-* spans when the round-4 libraries exist
  table2_estimators.tex / .md   Bloch vs bulk n_g vs a*H vs Ren: development RMS, held-out RMS (all
                                registered spans, split propagation phase / PB), period-sign test,
                                per-series RMS

No number is typed in here. Registered predictions come from the scorers (test57.PW/SHAPES,
test_round2.PRED, test_round3.registered() -> predict3.txt, test_round4.registered() -> predict4.txt);
measured spans and apertures from the 13-band-point builds (out/*-B13, out/coverage-*-B13); the verdict
rows that the scorers compute in main() (#57 qualitative, #62 substrate, #63 T3/T4, #65 P2-P4) are taken
from the scorers' own output. The held-out list is model/heldout_split.held_out() (n 20), extended here
with the #65 rows whose library JSON exists. Baselines: heldout_stats.bulk / heldout_stats.AH (as
oos_baselines.py), g1_baselines.records() (KHAL = bulk n_g, RENf = Ren phase index, BLOCHf = Bloch),
per_series.py's series. figures.py imports held_out() and held_stats() from here.
"""
import contextlib
import io
import json
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODEL = HERE / "model"
OUT = HERE / "out"
TAB = OUT / "tables"
sys.path.insert(0, str(MODEL))
with contextlib.redirect_stdout(io.StringIO()):  # heldout_stats and per_series print their reports at import
    import heldout_stats as HS  # noqa: E402
    import per_series as PS  # noqa: E402
import analyze as A  # noqa: E402
import g1_baselines as G  # noqa: E402
import heldout_split as HSP  # noqa: E402
import predict3 as P3  # noqa: E402
import test57 as T57  # noqa: E402
from ds_b13 import rows as cov_rows, ds  # noqa: E402
from ds_model import tau_req  # noqa: E402
import test_round2 as T2  # noqa: E402
import test_round3 as T3  # noqa: E402
import test_round4 as T4  # noqa: E402
import test_round5 as T5  # noqa: E402

R4DIR = OUT / "round4-B13"
R5DIR = OUT / "round5-B13"
MATTEX = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN", "sio2": "SiO$_2$", "al2o3": "Al$_2$O$_3$"}
MATMD = {"tio2": "TiO2", "si3n4": "Si3N4", "gan": "GaN", "sio2": "SiO2", "al2o3": "Al2O3"}


# ------------------------------------------------------------------ shared loaders
def lib_meta(f):
    """Library descriptors from a library JSON: material, substrate, kind, H (um), P (nm), w (nm)."""
    d = json.loads(Path(f).read_text())
    return dict(mat=d["material"], sub=d["substrate"], kind=d["kind"], H=d["height_um"],
                P=round(d["period_um"] * 1000), w=round(d["min_feature_um"] * 1000))


def stem_meta(stem):
    """Same descriptors parsed from a file stem 'kind-mat-on-sub-H1.00-P250-w60' (for unbuilt libraries)."""
    m = re.fullmatch(r"(\w+)-(\w+)-on-(\w+)-H([\d.]+)-P(\d+)-w(\d+)", stem)
    k, mat, sub, H, P, w = m.groups()
    return dict(mat=mat, sub=sub, kind=k, H=float(H), P=int(P), w=int(w))


def round_rows(T, rdir, tag, built_only=True):
    """Rows of a PB round scored by module T (registered span via T.registered()); RCWA from rdir."""
    reg = T.registered()
    rows = []
    for i, stem in T.STEM.items():
        f = rdir / f"{stem}.json"
        r = dict(id=i, round=tag, lib=stem, pred=reg[i], rcwa=None, built=f.exists())
        if f.exists():
            d = json.loads(f.read_text())
            assert d["n_band"] == 13 and abs(d["curve"][0]["threshold"] - 0.30) < 1e-9
            r.update(lib_meta(f), rcwa=d["curve"][0]["span_fs"], src=f)
            assert r["kind"] == "pb"
        else:
            r.update(stem_meta(stem))
        r["mech"] = r["kind"]
        if r["built"] or not built_only:
            rows.append(r)
    return rows


def round4_rows(built_only=True):
    """#65 rows (registered span from predict4.txt via test_round4.registered()); RCWA from out/round4-B13."""
    return round_rows(T4, R4DIR, "#65", built_only)


def round5_rows(built_only=True):
    """#66 rows (registered span from predict5.txt via test_round5.registered()); RCWA from out/round5-B13."""
    return round_rows(T5, R5DIR, "#66", built_only)


def held_out():
    """Every registered span prediction with a built library: heldout_split.held_out() (#57, #62, #63 T1;
    n 20) + the #65 rows that exist. Each row: id, round, lib, mech, pred, rcwa, ratio, win, pass, the library
    descriptors, and the bulk n_g / a*H baselines (heldout_stats.bulk / AH; NaN for holes, as oos_baselines)."""
    rows = HSP.held_out()
    for r in rows:
        r.update(lib_meta(HERE.parent.parent / r["src"]))
        assert r["kind"] == r["mech"]
    for r in round4_rows() + round5_rows():
        lo, hi = (T4.LO, T4.HI) if r["round"] == "#65" else (T5.LO, T5.HI)
        r["ratio"] = r["pred"] / r["rcwa"]
        r["win"] = f"[{lo:.2f}, {hi:.2f}]"
        r["pass"] = lo <= r["ratio"] <= hi
        rows.append(r)
    for r in rows:
        hole = r["mech"] == "holes"
        k = "pb" if r["mech"] == "pb" else "prop"  # cross: a(mat, prop), as oos_baselines.py
        r["bulk"] = float("nan") if hole else HS.bulk(r["mat"], r["H"])
        r["aH"] = float("nan") if hole else HS.AH[(r["mat"], k)] * r["H"]
    return rows


SUBSETS = (("all", lambda r: True),
           ("all but holes", lambda r: r["mech"] != "holes"),
           ("prop pillars", lambda r: r["mech"] == "prop"),
           ("non-PB", lambda r: r["mech"] != "pb"),
           ("PB", lambda r: r["mech"] == "pb"))


def held_stats(rows, col="pred", sel=lambda r: True):
    """n, RMS, bias, MAPE (%), pass count under each row's registered window, for one estimator column."""
    s = [r for r in rows if sel(r) and np.isfinite(r[col])]
    if not s:
        return dict(n=0)
    p = np.array([r[col] for r in s]); y = np.array([r["rcwa"] for r in s])
    e = p - y
    ok = []
    for r in s:
        lo, hi = (float(x) for x in r["win"].strip("[]").split(","))
        ok.append(lo <= r[col] / r["rcwa"] <= hi)
    return dict(n=len(s), rms=float(np.sqrt(np.mean(e ** 2))), bias=float(e.mean()),
                mape=float(100 * np.mean(np.abs(e) / y)), npass=int(sum(ok)), under=int((e < 0).sum()))


def records13():
    """g1_baselines.records() (36 full + 4 control) on the 13-band-point view, as heldout_stats.py does."""
    with tempfile.TemporaryDirectory() as t:
        for a in ("full", "full-M10", "control", "pw", "shapes"):
            (Path(t) / a).symlink_to(OUT / f"{a}-B13")
        A.OUT = Path(t)
        return G.records()


def run_main(mod, argv=()):
    """Run a scorer's main() with its own argv and return what it printed."""
    old = sys.argv
    sys.argv = [mod.__file__] + list(argv)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            mod.main()
    finally:
        sys.argv = old
    return buf.getvalue()


def line(text, start):
    """The one output line that starts with `start` (a regex, anchored at the line start)."""
    got = [s.strip() for s in text.splitlines() if re.match(start, s.strip())]
    assert len(got) == 1, (start, got)
    return got[0]


# ------------------------------------------------------------------ Table 1
def lib_text(r, tex):
    M = MATTEX if tex else MATMD
    kind = {"prop": "prop", "pb": "PB", "cross": "prop, cross", "holes": "prop, holes"}[r["kind"]]
    if tex:
        return (f"{M[r['mat']]}/{M[r['sub']]} {kind}, $H$ {r['H']:.2f}, $P$ {r['P']}, $w$ {r['w']}")
    return f"{M[r['mat']]}/{M[r['sub']]} {kind}, H {r['H']:.2f}, P {r['P']}, w {r['w']}"


def table1():
    """Rows: (section, cells) with cells = id, round, library, predicted, measured, ratio/dD, window, verdict."""
    rows = held_out()
    span = []
    for r in rows:
        v = "PASS" if r["pass"] else "FAIL"
        if "pass7" in r and r["pass7"] != r["pass"]:
            v += f" (7-pt: {'PASS' if r['pass7'] else 'FAIL'})"
        span.append(dict(id=r["id"], round=r["round"], lib=r, pred=f"{r['pred']:.2f}", meas=f"{r['rcwa']:.2f}",
                         ratio=f"{r['ratio']:.4f}" if round(r["ratio"], 3) in (0.85, 0.9, 1.05, 1.1) else f"{r['ratio']:.3f}",
                         win=r["win"], verdict=v))
    pend = [r["id"] for r in round4_rows(built_only=False) + round5_rows(built_only=False) if not r["built"]]

    # #63 T2: PB aperture at f, registered D_pred (model span + tau_tol, floored) vs achromat D_S
    r3, _ = T3.registered()
    t2 = []
    for i, (cfg, stem) in T3.STEM.items():
        if r3[i]["kind"] != "pb":
            continue
        cf = OUT / f"coverage-{cfg}-B13" / f"{stem}.json"
        if not cf.exists():
            continue
        D_S = json.loads(cf.read_text())["designs"]["achromat"]["d_s_contig_um"]
        dD = D_S - r3[i]["d_pred"]
        t2.append(dict(id=i + " T2", round="#63", lib=lib_meta(OUT / f"{cfg}-B13" / f"{stem}.json"),
                       pred=f"{r3[i]['d_pred']:.0f}", meas=f"{D_S:.0f}", ratio=f"{dD:+.0f}",
                       win=f"±{T3.DWIN:.0f} um", verdict="PASS" if abs(dD) <= T3.DWIN else "FAIL"))

    # rule-level rows, verdicts from the scorers' own output
    rules = []
    with tempfile.TemporaryDirectory() as t:  # #57 at 13 band points (the 2026-12-07 headline data rule)
        for a in ("pw", "shapes", "full-M10"):
            (Path(t) / a).symlink_to(OUT / f"{a}-B13")
        o13 = run_main(T57, ["--out", t])
    o7 = run_main(T57)  # as first scored (7 band points)
    crit = {"qualitative 1": "margin > 20 %", "qualitative 2": "ratio >= 2",
            "union": f"abs diff <= {T57.UNION_TOL_FS} fs"}
    for key, lab, rx in (("qualitative 1", "P 200 span below each other (P, w) span", r"(min margin [\d.]+ %)"),
                         ("qualitative 2", "period effect / min-feature effect (TiO2, H 1)", r"(ratio [\d.]+) \("),
                         ("union", "pillars+holes+cross span vs pillars-only span", r"(diff [+\-\s\d.]+ fs)")):
        a13, a7 = line(o13, key), line(o7, key)
        v13, v7 = a13.rsplit("->", 1)[1].split()[0], a7.rsplit("->", 1)[1].split()[0]
        val = re.search(rx, a13).group(1).strip()
        rules.append(dict(id=f"#57 {key.replace('qualitative ', 'Q')}", round="#57", lib=lab, pred="",
                          meas=" ".join(val.split()), ratio="", win=crit[key],
                          verdict=v13 + ("" if v7 == v13 else f" (7-pt: {v7})")))
    o2 = run_main(T2)
    s = line(o2, "substrate test")
    rules.append(dict(id="#62 substrate", round="#62", lib="R2-1 vs R2-2 (SiO2 vs Al2O3) within 10 % of mean",
                      pred="", meas=re.search(r"difference ([\d.]+ %)", s).group(1), ratio="", win="<= 10 %",
                      verdict=s.rsplit("->", 1)[1].split()[0]))
    o3 = run_main(T3)
    s3 = line(o3, "T1 span:")
    m3 = re.search(r"T3 resonance rule: (\d+)/(\d+) agree", s3)
    k3, n3 = int(m3.group(1)), int(m3.group(2))
    rules.append(dict(id="#63 T3", round="#63", lib="a-priori resonance flag: flagged fails T1/T2, clear passes",
                      pred="", meas=f"{k3}/{n3} agree", ratio="", win="all agree",
                      verdict="PASS" if k3 == n3 else "FAIL",
                      note=f"T3 registered no numeric pass rate; it is scored as agreement, and {n3 - k3} "
                           f"disagreements of {n3} are recorded as a failed rule (r1-g3-freeze.md)"))
    s4 = line(o3, r"T4: \d")
    m4 = re.search(r"T4: (\d+)/(\d+) of the not-flagged pass \((\d+) %; success >= (\d+) %\) -> (\w+);"
                   r"\s+all: (\d+)/(\d+);\s+naive baseline \(not scored\): (\d+)/(\d+)", s4)
    g = m4.groups()
    rules.append(dict(id="#63 T4", round="#63", lib="PB D_S at f/2, 22 dev libraries (RCWA span + tau_tol)",
                      pred="", meas=f"{g[0]}/{g[1]} not flagged ({g[5]}/{g[6]} all)", ratio="",
                      win=f">= {g[3]} % pass", verdict=g[4],
                      note=f"T4: sqrt(f) transfer only (naive baseline {g[7]}/{g[8]})"))
    if any(r["round"] == "#65" for r in rows):
        o4 = run_main(T4, ["--out", str(R4DIR.parent)])
        s5 = line(o4, "P1 span:")
        m5 = re.search(r"P2 cut span: (\d+)/(\d+) pass\s+P3 direction: (\d+)/(\d+) below 1 \(sign test p ([\d.]+); "
                       r"([\w ]+)\)\s+P4 mechanism: (\d+)/(\d+) agree", s5)
        h = m5.groups()
        rules.append(dict(id="#65 P2", round="#65", lib="span of atoms with fit RMS <= 0.45 rad", pred="",
                          meas=f"{h[0]}/{h[1]} pass", ratio="", win="[0.90, 1.10] per library",
                          verdict=f"{h[0]}/{h[1]} (no aggregate rule registered)"))
        rules.append(dict(id="#65 P3", round="#65", lib="direction: model/RCWA < 1 in >= 5 of 6", pred="",
                          meas=f"{h[2]}/{h[3]} below 1 (p {h[4]})", ratio="", win=">= 5/6",
                          verdict="PASS" if h[5] == "SUPPORTED" else ("FAIL" if h[3] == "6" else "pending")))
        rules.append(dict(id="#65 P4", round="#65", lib="each P1-low fail passes P2", pred="",
                          meas=f"{h[6]}/{h[7]} agree", ratio="", win="all agree",
                          verdict="vacuous" if h[7] == "0" else ("PASS" if h[6] == h[7] else "FAIL")))
    if any(r["round"] == "#66" for r in rows):
        o5 = run_main(T5, ["--out", str(R5DIR.parent)])
        q2 = re.search(r"Q2 mechanism: (\d+)/(\d+) resonant libraries pass the cut span -> (\w+)", o5).groups()
        q3 = re.search(r"Q3 direction: (\d+)/(\d+) pairs -> (\w+)", o5).groups()
        q4 = re.search(r"Q4 resonance rule: (\d+)/(\d+) agree -> (\w+)", o5).groups()
        rules.append(dict(id="#66 Q2", round="#66", lib="resonant libraries: span of atoms with fit RMS <= 0.45 rad",
                          pred="", meas=f"{q2[0]}/{q2[1]} pass", ratio="", win=">= 75 % (>= 3 resonant)",
                          verdict=q2[2]))
        rules.append(dict(id="#66 Q3", round="#66", lib="ratio at P220 > at P280 (TiO2, Si3N4)", pred="",
                          meas=f"{q3[0]}/{q3[1]} pairs", ratio="", win="both", verdict=q3[2]))
        rules.append(dict(id="#66 Q4", round="#66", lib="library-level resonance rule (material, substrate, P)",
                          pred="", meas=f"{q4[0]}/{q4[1]} agree", ratio="", win="6/6", verdict=q4[2]))
    # T2 context, computed as model/t2t4_baselines.py does: tau_tol from the dev PB standard-picker D_S, and the
    # constant-D baseline (median dev PB achromat D_S at f) under the same window
    devpb = [d for d in cov_rows() if d["kind"] == "pb"]
    std = sorted({ds(d, "standard") for d in devpb})
    assert len(std) == 1
    tol0 = tau_req(std[0], P3.F)
    constD = float(np.median([ds(d, "achromat") for d in devpb]))
    nconst = sum(abs(float(r["meas"]) - constD) <= T3.DWIN for r in t2)
    win = {"#57": (T57.LO, T57.HI), "#62": (T2.LO, T2.HI), "#63": (T3.LO, T3.HI), "#65": (T4.LO, T4.HI), "#66": (T5.LO, T5.HI)}
    notes = ["Span windows (predicted/RCWA): " + "; ".join(f"{k} [{a:.2f}, {b:.2f}]" for k, (a, b) in win.items())
             + ". #57 was first scored at 7 band points; where the 7-point verdict differs it is given in brackets",
             f"T2 D_pred is the registered number: model span + tau_tol, tau_tol = tau_req({std[0]:.0f} um) = "
             f"{tol0:.3f} fs (all {len(devpb)} dev PB libraries have standard-picker D_S = {std[0]:.0f} um), floored "
             f"to the 2 um grid. A constant D = {constD:.0f} um (median dev PB D_S) also passes T2 {nconst}/{len(t2)} "
             f"(model/t2t4_baselines.txt)"]
    notes += [n["note"] for n in rules if "note" in n]
    notes.append("w = minimum feature/gap (nm); P = period (nm); H = height (um)")
    if pend:
        notes.append(f"#65/#66 not yet built (skipped): {', '.join(pend)}")
    secs = [("Library span (fs); pass if predicted/RCWA within the registered window", span),
            (f"PB Strehl-0.8 aperture D_S (um) at f = {P3.F:.2f} um; pass if D_S within D_pred ±{T3.DWIN:.0f} um", t2),
            ("Rule-level tests", rules)]
    return secs, notes


def write_table1():
    secs, notes = table1()
    scored = {s: [r for r in rows if r["verdict"].split()[0] in ("PASS", "SUCCESS", "FAIL")] for s, rows in secs}
    npass = {s: (sum(r["verdict"].split()[0] in ("PASS", "SUCCESS") for r in rows), len(rows)) for s, rows in scored.items()}
    # ---- markdown
    md = ["# Table 1. Every registered prediction and its verdict", "",
          "Generated by research/r1/tables.py; RCWA at 13 band points (the 2026-12-07 headline data rule).", ""]
    hdr = "| id | round | library / test | predicted | measured | ratio or dD | window | verdict |"
    for title, rows in secs:
        md += [f"**{title}** ({npass[title][0]}/{npass[title][1]} PASS)", "", hdr, "|" + "---|" * 8]
        for r in rows:
            lib = lib_text(r["lib"], False) if isinstance(r["lib"], dict) else r["lib"]
            md.append(f"| {r['id']} | {r['round']} | {lib} | {r['pred']} | {r['meas']} | {r['ratio']} | "
                      f"{r['win']} | {r['verdict']} |")
        md.append("")
    md += ["Notes:"] + [f"- {n}." for n in notes]
    (TAB / "table1_registered.md").write_text("\n".join(md) + "\n")

    # ---- LaTeX (booktabs, no colour)
    def esc(s):
        return (str(s).replace("#", r"\#").replace("%", r"\%").replace("<=", r"$\le$").replace(">=", r"$\ge$")
                .replace(">", r"$>$").replace("<", r"$<$").replace("±", r"$\pm$")
                .replace("dD", r"$\Delta D$").replace("D_S", r"$D_S$").replace("D_pred", r"$D_\mathrm{pred}$")
                .replace("tau_tol", r"$\tau_\mathrm{tol}$").replace("tau_req", r"$\tau_\mathrm{req}$")
                .replace("sqrt(f)", r"$\sqrt{f}$").replace("t2t4_baselines", r"t2t4\_baselines")
                .replace("SiO2", "SiO$_2$").replace("Al2O3", "Al$_2$O$_3$").replace("TiO2", "TiO$_2$")
                .replace(" um", r" $\mu$m").replace("(um)", r"($\mu$m)").replace("—", "---"))
    tx = [r"% Generated by research/r1/tables.py -- do not edit by hand.",
          r"\begin{table*}[htbp]", r"\centering", r"\footnotesize", r"\setlength{\tabcolsep}{4pt}",
          r"\caption{Every registered prediction and its verdict. RCWA at 13 band points.}",
          r"\label{tab:registered}",
          r"\begin{tabular}{@{}l l >{\raggedright\arraybackslash}p{5.0cm} r >{\raggedright\arraybackslash}p{2.4cm} r l l@{}}",
          r"\toprule",
          r"ID & Round & Library / test & Pred. & Measured & Ratio/$\Delta D$ & Window & Verdict \\",
          r"\midrule"]
    for k, (title, rows) in enumerate(secs):
        if k:
            tx.append(r"\midrule")
        tx.append(r"\multicolumn{8}{l}{\textit{" + esc(title) + f" ({npass[title][0]}/{npass[title][1]} pass)" + r"}} \\")
        for r in rows:
            lib = lib_text(r["lib"], True) if isinstance(r["lib"], dict) else esc(r["lib"])
            tx.append(" & ".join([esc(r["id"]), esc(r["round"]), lib, r["pred"], esc(r["meas"]), r["ratio"],
                                  esc(r["win"]), esc(r["verdict"])]) + r" \\")
    tx += [r"\bottomrule", r"\end{tabular}", r"\par\smallskip",
           r"\begin{minipage}{0.95\textwidth}\footnotesize",
           " ".join(esc(n) + "." for n in notes),
           r"\end{minipage}", r"\end{table*}"]
    (TAB / "table1_registered.tex").write_text("\n".join(tx) + "\n")
    print(f"wrote {TAB / 'table1_registered'}.tex/.md")


# ------------------------------------------------------------------ Table 2
EST = (("Bloch", "pred", "BLOCHf"), ("bulk n_g", "bulk", "KHAL"), ("a*H", "aH", "aH"), ("Ren", None, "RENf"))


def table2():
    """Rows of (label, {estimator: cell text}). Missing cells are '—'."""
    rec = records13()
    full = [r for r in rec if r["cfg"] == "full"]
    for r in full + [r for r in rec if r["cfg"] == "control"]:
        r["aH"] = HS.AH[(r["mat"], r["kind"])] * r["H"]  # in-sample for the 36 'full' libraries (fit set)
    rows = held_out()
    out = []

    def dev(sel, lab):
        cells = {}
        for name, _, col in EST:
            s = [r for r in full if sel(r)]
            e = np.array([r[col] - r["meas"] for r in s])
            cells[name] = f"{np.sqrt(np.mean(e ** 2)):.2f}"
        out.append(("Development RMS (fs); a*H in-sample (fitted here)", f"{lab} (n {len(s)})", cells))

    dev(lambda r: True, "all")
    dev(lambda r: r["kind"] == "prop", "prop")
    dev(lambda r: r["kind"] == "pb", "PB")
    rnd = sorted({r["round"] for r in rows})
    passrows = []
    for lab, sel in SUBSETS:
        cells, pcells = {}, {}
        for name, col, _ in EST:
            st = held_stats(rows, col, sel) if col is not None else dict(n=0)
            if st["n"] == 0 or (lab == "all" and name != "Bloch"):  # holes: no bulk/a*H class (n differs)
                cells[name] = pcells[name] = "—"
                continue
            cells[name] = f"{st['rms']:.2f}"
            pcells[name] = f"{st['npass']}/{st['n']}"
        nB = held_stats(rows, "pred", sel)["n"]
        out.append(("Held-out RMS (fs)", f"{lab} (n {nB})", cells))
        passrows.append(("Held-out pass, registered windows", f"{lab} (n {nB})", pcells))
    # #57 + #62 without holes: the oos_baselines.py set (n 12)
    early = lambda r: r["round"] in ("#57", "#62") and r["mech"] != "holes"  # noqa: E731
    cells = {}
    for name, col, _ in EST:
        cells[name] = "—" if col is None else f"{held_stats(rows, col, early)['rms']:.2f}"
    out.append(("Held-out RMS (fs)", f"#57 + #62, no holes (n {held_stats(rows, 'pred', early)['n']})", cells))
    out += passrows

    # period sign test: the 4 control libraries swap the substrate, which changes P by the period rule
    ctrl = [r for r in rec if r["cfg"] == "control"]
    score = {name: 0 for name, *_ in EST}
    nper = 0
    for r in ctrl:
        m = [f for f in full if (f["kind"], f["mat"], f["H"]) == (r["kind"], r["mat"], r["H"])]
        assert len(m) == 1
        f = m[0]
        dm = r["meas"] - f["meas"]
        nper += 1
        for name, _, col in EST:
            dp = r[col] - f[col]
            score[name] += abs(dp) > 1e-9 and np.sign(dp) == np.sign(dm)
    out.append(("Period sign test", f"substrate swap (n {nper})", {k: f"{v}/{nper}" for k, v in score.items()}))

    for s in PS.series:  # per-series RMS, development (as per_series.py)
        sel = [r for r in full if (r["mat"], r["kind"]) == s]
        cells = {name: f"{np.sqrt(np.mean([(r[col] - r['meas']) ** 2 for r in sel])):.2f}" for name, _, col in EST}
        out.append(("Per-series development RMS (fs)", f"{MATMD[s[0]]} {'PB' if s[1] == 'pb' else 'prop'} (n {len(sel)})",
                    cells))
    return out, rnd


def write_table2():
    rows, rnd = table2()
    names = [n for n, *_ in EST]
    md = ["# Table 2. Span estimators: development, held-out, period sign, per series", "",
          "Generated by research/r1/tables.py; RCWA at 13 band points.", "",
          "| quantity | " + " | ".join(names) + " |", "|" + "---|" * (len(names) + 1)]
    for grp, lab, c in rows:
        md.append(f"| {grp}: {lab} | " + " | ".join(c.get(n, "—") for n in names) + " |")
    md += ["", "Notes:",
           "- Bloch = fundamental Bloch-mode group index, fully predictive (BLOCHf; held out: the registered "
           "predictions). bulk n_g = H (n_g,bulk - 1)/c (Khalilian). a*H = a(material, kind) fitted on the 36 "
           "development libraries (in-sample there; 6 parameters). Ren = Bloch-mode phase index (Ren 2022 Eq. 1 "
           "form, RENf).",
           f"- Held-out set: every registered span prediction with a built library (rounds {', '.join(rnd)}); "
           "pass counts use each item's registered window. Holes have no bulk/a*H class, so the 'all' row is "
           "Bloch only; 'all but holes' compares all estimators on the same libraries.",
           "- Ren held out: '—' (the stored Bloch-mode cache has no phase index on those libraries' fill grids).",
           "- Period sign test: sign of the span change when the substrate swap changes P (4 control libraries); "
           "bulk n_g and a*H do not depend on P, so they predict no change.",
           "- Source scripts: model/heldout_split.py, heldout_stats.py, oos_baselines.py, g1_baselines.py, "
           "per_series.py."]
    (TAB / "table2_estimators.md").write_text("\n".join(md) + "\n")

    def tex(s):
        return (s.replace("#", r"\#").replace("a*H", r"$aH$").replace("n_g", r"$n_g$").replace("—", "---")
                .replace("Si3N4", "Si$_3$N$_4$").replace("TiO2", "TiO$_2$"))
    tx = [r"% Generated by research/r1/tables.py -- do not edit by hand.",
          r"\begin{table}[htbp]", r"\centering", r"\footnotesize", r"\setlength{\tabcolsep}{3pt}",
          r"\caption{Span estimators: RMS of predicted $-$ RCWA span (fs), and held-out pass counts under each "
          r"item's registered window.}",
          r"\label{tab:estimators}",
          r"\begin{tabular}{@{}l" + "c" * len(names) + "@{}}", r"\toprule",
          " & " + " & ".join(tex(n) for n in names) + r" \\"]
    prev = None
    for grp, lab, c in rows:
        if grp != prev:
            tx += [r"\midrule", r"\multicolumn{" + str(len(names) + 1) + r"}{@{}l}{\textit{" + tex(grp) + r"}} \\"]
        prev = grp
        tx.append(r"\quad " + tex(lab) + " & " + " & ".join(tex(c.get(n, "—")) for n in names) + r" \\")
    tx += [r"\bottomrule", r"\end{tabular}", r"\par\smallskip",
           r"\begin{minipage}{0.95\columnwidth}\footnotesize",
           r"Bloch: fundamental Bloch-mode group index, zero parameters (held out: the registered predictions). "
           r"Bulk $n_g$: $H(n_{g,\mathrm{bulk}}-1)/c$. $aH$: $a$(material, mechanism) fitted on the "
           + f"development libraries (in-sample there). Ren: Bloch-mode phase index. Held out: every registered span "
           f"with a built library (rounds {', '.join(rnd)}".replace("#", r"\#")
           + r"); holes have no bulk or $aH$ class. Period sign test: substrate swaps that change $P$; bulk $n_g$ and "
           r"$aH$ do not depend on $P$. Ren held out: not available (no stored phase index on those fill grids).",
           r"\end{minipage}", r"\end{table}"]
    (TAB / "table2_estimators.tex").write_text("\n".join(tx) + "\n")
    print(f"wrote {TAB / 'table2_estimators'}.tex/.md")


def main() -> int:
    TAB.mkdir(parents=True, exist_ok=True)
    write_table1()
    write_table2()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
