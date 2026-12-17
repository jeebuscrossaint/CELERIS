#!/usr/bin/env python3
"""R1 paper figures (static PDF + PNG) from the R1 outputs and the model scripts.

    python research/r1/figures.py            # all figures that have data
    python research/r1/figures.py --only fig1

Writes research/r1/out/figs/ (gitignored; the paper copies what it uses). Every figure
is regenerated from data: no number is typed in here except labels.

  fig1  span estimates vs measured RCWA span, 36 + 4 libraries: Bloch model, Khalilian
        bulk-n_g estimate, Ren phase-index estimate (small multiples, shared axes)
  fig2  Bloch-mode group index vs fill, TiO2 square pillars, P = 200/250/300 nm, with
        the bulk group index: the period sets the peak, and the peak exceeds bulk
  fig3  design chart: model eta_PM vs period for w = 40-100 nm (TiO2 prop, H 1 um),
        with measured libraries (full-M10 P300 w60; the #57 pw libraries when built)
  fig4  LPA check: per-atom delay inside 1D supercells vs periodic (needs night1)
  fig5  D_S (Strehl >= 0.8, 2 um grid) vs the span + tolerance prediction (needs night3)

Data: every figure reads the 13-band-point builds (out/*-B13, out/coverage-*-B13), per the
headline data rule fixed on 2026-12-07 (DEVIATIONS.md). Set B13 = False to redraw the 7-point
sensitivity versions.

Colours: validated categorical slots 1-3 (dataviz skill palette; orange/aqua are below
3:1 on white, so each material also has its own marker and a legend). Sequential
encoding for period / w uses one blue ramp, ordinal steps >= 250.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "model"))
OUT = HERE / "out"
FIGS = OUT / "figs"
B13 = True  # 2026-12-07 rule: figures use the 13-band-point builds


def res(name):
    """Result directory for a config name, following the B13 switch."""
    return OUT / (f"{name}-B13" if B13 else name)


_VIEW = None


def analyze_view():
    """Point analyze.OUT at a view whose full/full-M10/control/pw/shapes are the B13 builds
    (as model/stats_b13.py does), so g1_baselines.records() reads the 13-point data."""
    global _VIEW
    import tempfile
    import analyze as A
    if not B13:
        return
    if _VIEW is None:
        _VIEW = tempfile.TemporaryDirectory()
        for a in ("full", "full-M10", "control", "pw", "shapes"):
            (Path(_VIEW.name) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(_VIEW.name)

MAT = {  # material -> (label, colour, marker)
    "tio2": ("TiO$_2$/SiO$_2$", "#257de0", "o"),
    "si3n4": ("Si$_3$N$_4$/SiO$_2$", "#f47230", "s"),
    "gan": ("GaN/Al$_2$O$_3$", "#00b894", "^"),
}
BLUE = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96"]  # ordinal, light -> dark
INK, INK2, GRID = "#1a1a1a", "#5c5c5c", "#e6e6e6"

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 1.5,
    "savefig.bbox": "tight", "savefig.dpi": 300, "pdf.fonttype": 42,
})


def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}")
    plt.close(fig)
    print(f"wrote {FIGS / name}.pdf/.png")


def fig1():
    import g1_baselines as G
    analyze_view()
    rec = G.records()
    panels = [("BLOCHf", "Bloch group index (this work)"),
              ("KHAL", "Bulk group index [Khalilian 2026]"),
              ("REN", "Bloch phase index [Ren 2022]")]
    lim = (0, 11.5)
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5), sharex=True, sharey=True)
    for ax, (col, title) in zip(axs, panels):
        x = np.linspace(*lim, 2)
        ax.fill_between(x, 0.9 * x, 1.1 * x, color=GRID, lw=0, zorder=0)
        ax.plot(x, x, color=INK2, lw=0.8, zorder=1)
        for r in rec:
            lab, c, mk = MAT[r["mat"]]
            filled = r["kind"] == "prop"
            swap = r["cfg"] != "full"  # substrate swap: drawn above the held-out stars
            ax.scatter(r["meas"], r[col], s=30 if swap else 22, marker=mk,
                       facecolor=(mcolors.to_rgba(c, 0.45) if swap else c) if filled
                       else ("none" if swap else "white"),
                       edgecolor=INK if swap else c, linewidth=1.2 if swap else 1.0,
                       zorder=5 if swap else 3)
        y = np.array([r["meas"] for r in rec if r["cfg"] == "full"])
        p = np.array([r[col] for r in rec if r["cfg"] == "full"])
        rms = np.sqrt(np.mean((p - y) ** 2)); mape = 100 * np.mean(np.abs(p - y) / y)
        ax.text(0.04, 0.96, f"RMS {rms:.2f} fs\nMAPE {mape:.0f} %", transform=ax.transAxes,
                va="top", ha="left", color=INK, fontsize=7)
        ax.set_title(title, color=INK)
        ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
        ax.set_xlabel("RCWA library span (fs)")
    axs[0].set_ylabel("estimated span (fs)")
    # Held-out: the pre-registered tests, #57 (test57.py) and round 2 #62 (test_round2.py),
    # predictions from the scorers (the single source), spans from the 13-point builds.
    import test57 as T
    import test_round2 as T2
    held = []
    for (P, w), (ps, _) in T.PW.items():
        f = res("pw") / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json"
        if f.exists():
            held.append((json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    for fam, ps in T.SHAPES.items():
        f = res("shapes") / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json"
        if f.exists():
            held.append((json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    for dname, stem, ps in T2.PRED.values():
        f = OUT / dname / f"{stem}.json"
        if f.exists():
            held.append((json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    for m_, p_ in held:
        axs[0].scatter(m_, p_, marker="*", s=34, facecolor=INK, edgecolor="white", linewidth=0.4, zorder=4)
    hs = [plt.Line2D([], [], ls="", marker=MAT[m][2], color=MAT[m][1], label=MAT[m][0]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", color=INK2, label="propagation phase"),
           plt.Line2D([], [], ls="", marker="o", mfc="white", color=INK2, label="PB"),
           plt.Line2D([], [], ls="", marker="o", mfc="none", mec=INK, mew=1.2, label="substrate swap"),
           plt.Line2D([], [], ls="", marker="*", ms=7, mfc=INK, mec="white", label="pre-registered test")]
    fig.legend(handles=hs, loc="lower center", ncol=7, frameon=False, bbox_to_anchor=(0.5, -0.08),
               columnspacing=1.0, handletextpad=0.3)
    save(fig, "fig1_estimates_vs_rcwa")


def fig2():
    import predict as Pm
    C = Pm.C
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    for i, P in enumerate((0.20, 0.25, 0.30)):
        f, g = Pm.curve("tio2", P, "rect")
        w = 0.06
        ok = (f >= w / P - 1e-9) & (f <= 1 - w / P + 1e-9)
        col = BLUE[2 * i]
        ax.plot(f, g, color=col, lw=0.8, ls=":", zorder=2)
        ax.plot(f[ok], g[ok], color=col, lw=1.8, zorder=3, label=f"P = {P*1000:.0f} nm")
    lams = Pm.LAMS
    om = 2 * np.pi * C / np.array(lams)
    ph = 2 * np.pi / np.array(lams) * np.array([Pm.MAT["tio2"][f"{l:.6f}"][0] for l in lams])
    x = om - om.mean()
    ngb = float(np.dot(x, ph - ph.mean()) / np.dot(x, x)) * C
    ax.axhline(ngb, color=INK2, lw=1.0, ls="--", zorder=1)
    ax.text(0.11, ngb + 0.04, f"bulk TiO$_2$ $n_g$ = {ngb:.2f}", color=INK2, fontsize=7, va="bottom")
    ax.set_xlabel("fill factor (square pillar)")
    ax.set_ylabel("Bloch-mode group index $n_{g,B}$")
    ax.set_xlim(0.08, 0.92)
    h, _ = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], color=INK2, lw=0.8, ls=":", label="outside 60 nm feature/gap"))
    ax.legend(handles=h, frameon=False, loc="lower right", fontsize=6.5)
    save(fig, "fig2_ng_vs_fill")


def fig3():
    import predict as Pm
    C, FBW = Pm.C, Pm.FBW
    n_c = Pm.ncen("tio2")
    Ps = np.array([0.20, 0.25, 0.30])
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    ws = (0.04, 0.06, 0.08, 0.10)
    for i, w in enumerate(ws):
        eta = []
        for P in Ps:
            lo, hi = w / P, 1 - w / P
            a, b = Pm.rng("tio2", P, [("rect", (max(lo, .1), min(hi, .9))),
                                       ("ellipse", (max(lo, .1), min(hi, .9)))])
            eta.append(FBW * (b - a) / (n_c - 1))
        ax.plot(Ps * 1000, eta, color=BLUE[i + 1], marker="o", ms=4, label=f"w = {w*1000:.0f} nm")
    meas = []
    ref = res("full-M10") / "prop-tio2-on-sio2-H1.00.json"
    if ref.exists():
        meas.append((300, 60, json.loads(ref.read_text())))
    for f in sorted(res("pw").glob("*.json")):
        d = json.loads(f.read_text())
        meas.append((round(d["period_um"] * 1000), round(d["min_feature_um"] * 1000), d))
    for P, w, d in meas:
        y = d["curve"][0]["eta_pm"]
        ax.scatter(P, y, marker="D", s=26, facecolor="white", edgecolor=INK, linewidth=1.2, zorder=4)
        # Points closer than 0.03 at the same period: the upper label goes up, the lower one down.
        near = [d2["curve"][0]["eta_pm"] for P2, w2, d2 in meas
                if P2 == P and w2 != w and abs(d2["curve"][0]["eta_pm"] - y) < 0.03]
        dy = -3 if not near else (2 if y >= max(near) else -9)
        ax.annotate(f"w{w}", (P, y), textcoords="offset points", xytext=(5, dy), fontsize=6, color=INK2)
    ax.set_xlabel("lattice period P (nm)")
    ax.set_ylabel(r"$\eta_\mathrm{PM}$ (fraction of bound)")
    ax.set_xticks(Ps * 1000)
    h, l = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], ls="", marker="D", mfc="white", mec=INK, label="RCWA library"))
    ax.legend(handles=h, frameon=False, loc="lower right", fontsize=6.5)
    save(fig, "fig3_design_chart")


def fig4():
    """LPA check (R1.6): supercell vs periodic delay per atom, TE and TM."""
    src = next((OUT / n for n in ("lpa-M12-cut.json", "lpa-M16.json", "lpa-M12.json")
                if (OUT / n).exists()), None)
    if src is None:
        print("fig4: no out/lpa-M16.json or lpa-M12.json yet (night1) -- skipped")
        return
    d = json.loads(src.read_text())
    groups = {"sorted": ("sorted (lens-like ramp)", "#257de0", "o"),
              "alternating": ("alternating extremes", "#f47230", "s"),
              "random": ("random orders", "#00b894", "^")}
    fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.6), sharex=False, sharey=False)
    for ax, pol in zip(axs, ("TE", "TM")):
        res = d["results"][pol]
        lpa = np.array(res["lpa_fs"])
        lo, hi = lpa.min() - 1, lpa.max() + 1
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8)
        for name, r in res.items():
            if not isinstance(r, dict):
                continue
            key = "random" if name.startswith("random") else name
            lab, c, mk = groups[key]
            ax.scatter(lpa, r["sc_fs"], s=14, marker=mk, facecolor="white", edgecolor=c,
                       linewidth=0.9, label=lab if name in ("sorted", "alternating", "random0") else None)
        ax.set_title(f"{pol}: LPA span {res['lpa_span_fs']:.2f} fs", color=INK)
        ax.set_xlabel("periodic (LPA) delay (fs)")
        ax.set_ylabel("delay inside supercell (fs)")
    axs[0].legend(frameon=False, fontsize=6.5, loc="upper left")
    matl = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}.get(d["material"], d["material"])
    fig.suptitle(f"{matl} ridges, P = {d['period_um']*1000:.0f} nm, H = {d['height_um']} $\\mu$m, "
                 f"{d['n_atoms']} atoms, M = {d['M_cell']}/cell", fontsize=7, color=INK2, y=1.02)
    save(fig, "fig4_lpa_check")


def fig5():
    """Strehl >= 0.8 aperture D_S (achromatic picker, 2 um grid) vs the aperture predicted from the
    span plus each library's own no-delay-engineering tolerance (model/ds_model.py). 13-point data only."""
    if not B13:
        print("fig5: drawn from the 13-point coverage runs only -- skipped")
        return
    import ds_model as DM
    rows = DM.rows()
    if not rows:
        print("fig5: no 2 um-grid coverage results yet (night3) -- skipped")
        return
    MATL = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}
    fig, ax = plt.subplots(figsize=(3.4, 3.4))
    lo, top = 8, 46
    ax.plot([lo, top], [lo, top], color=INK2, lw=0.8, zorder=1)
    ax.axhline(20, color=GRID, lw=1.2, ls="--", zorder=0)
    ax.text(lo + 0.5, 20.5, "standard picker (all PB)", color=INK2, fontsize=6, va="bottom")
    for d in rows:
        f = d["focal_um"]
        tol = DM.tau_req(DM.ds(d, "standard"), f)
        x, y = DM.d_of_tau(d["span_fs"] + tol, f), DM.ds(d, "achromat")
        _, c, mk = MAT[d["material"]]
        if d["kind"] in ("holes", "cross"):
            c, mk = INK2, {"holes": "X", "cross": "P"}[d["kind"]]
        res = d["kind"] == "pb" and DM.maxrms(d) > DM.RES_RMS
        ax.scatter(x, y, marker=mk, s=22, facecolor="white" if d["kind"] == "pb" else c,
                   edgecolor=INK if res else c, linewidth=1.6 if res else 1.0, zorder=3)
    ax.set_xlim(lo, top); ax.set_ylim(lo, top); ax.set_aspect("equal")
    ax.set_xlabel(r"predicted from span + tolerance ($\mu$m)")
    ax.set_ylabel(r"Strehl $\geq$ 0.8 aperture $D_S$ ($\mu$m)")
    hs = [plt.Line2D([], [], ls="", marker=MAT[m][2], color=MAT[m][1], label=MATL[m]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", color=INK2, label="propagation phase"),
           plt.Line2D([], [], ls="", marker="o", mfc="white", color=INK2, label="PB"),
           plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK, mew=1.6,
                      label="PB, atom fit RMS > 0.7 rad"),
           plt.Line2D([], [], ls="", marker="X", color=INK2, label="holes"),
           plt.Line2D([], [], ls="", marker="P", color=INK2, label="cross")]
    ax.legend(handles=hs, frameon=False, fontsize=6, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, -0.16), columnspacing=0.8, handletextpad=0.3)
    save(fig, "fig5_ds_vs_dlib")


FIGURES = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=sorted(FIGURES), default=None)
    a = ap.parse_args()
    for name, fn in FIGURES.items():
        if a.only in (None, name):
            fn()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
