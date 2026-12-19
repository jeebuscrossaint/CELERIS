"""R1 sweep driver: delay span and fraction of the achromatic limit, per library.

For every (material, substrate, height, library kind) in a config this script:

1. picks the lattice period so the cell is subwavelength in the substrate at the
   shortest band wavelength (no propagating substrate orders; issue #30),
2. limits the fill range by an assumed minimum feature and minimum gap,
3. builds the dispersive library with CELERIS (propagation-phase squares + circles,
   or a Pancharatnam-Berry rectangle grid) with N band points,
4. reports the delay span as a curve against an efficiency threshold (metric.md §4),
   with eta_DL, eta_PM and D_lib from metric.py,
5. rebuilds the library with 2N-1 band points and reports how much each span moves
   (band-sampling convergence; issue #21 showed coarse bands alias).

Usage (from the repo root, with the celeris Python package installed):

    python research/r1/sweep.py run --config smoke
    python research/r1/sweep.py run --config pilot
    python research/r1/sweep.py report --config pilot

Each library is written to research/r1/out/<config>/<key>.json and skipped on a
re-run if the file exists, so a long sweep can be interrupted and resumed.

Results are only valid with the refined band unwrap (#21, PR #29); the script
refuses to run against a celeris build without `n_refined_samples`.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import metric  # noqa: E402  (same directory)

# Lens used to turn a delay span into a diameter: the Chen-2018 achromat
# (NA 0.20, D 26.4 um -> f = 64.67 um). Fixed so every row is comparable.
FOCAL_UM = 13.2 / math.tan(math.asin(0.20))

# Efficiency thresholds for the span-vs-efficiency curve. For PB atoms the
# amplitude is mean |a_cross|; for propagation-phase atoms it is mean |t|.
THRESHOLDS = (0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90)

# Linear-phase cut: an atom whose unwrapped phase deviates from its linear fit in omega
# by more than ~0.45 rad RMS cannot act as a pure delay element by itself (Marechal:
# S >= 0.8 needs ~0.45 rad RMS wavefront error). Reported as an extra span column.
RMS_CUT_RAD = 0.45


def band_power(kind: str, a) -> list[float]:
    """Per-band-sample power efficiency of one atom: |t|^2 (prop/holes/cross) or |a_cross|^2 (pb)."""
    if kind == "pb":
        return [abs(complex(c)) ** 2 for c in a.cross]
    return [x * x for x in a.amplitude]

# Configs. Fabrication limits are ASSUMED round numbers, not taken from a process;
# they are recorded in every output file and can be changed per config.
CONFIGS = {
    # Plumbing check: seconds, not physics.
    "smoke": dict(
        band=(0.470, 0.670), n_band=5, M=3, n_fill=4, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 0.6, "prop"), ("tio2", "sio2", 0.6, "pb")],
    ),
    # First real look: TiO2 on fused silica, two heights, both kinds.
    "pilot": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=10, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[(m, s, h, k) for (m, s) in [("tio2", "sio2")]
                   for h in (0.6, 1.0) for k in ("prop", "pb")],
    ),
    # The study grid (materials x heights x kinds). Heights stop where the aspect
    # ratio height / min_feature passes ~25.
    "full": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[(m, s, h, k)
                   for (m, s) in [("tio2", "sio2"), ("si3n4", "sio2"), ("gan", "al2o3")]
                   for h in (0.4, 0.6, 0.8, 1.0, 1.2, 1.5)
                   for k in ("prop", "pb")],
    ),
    # Fourier-order (M) convergence check (#34): run with --M 8 / --M 10 and compare
    # against "full" (M = 6). H = 1.0 per material and kind, plus the worst
    # band-convergence case (TiO2 PB H = 0.8).
    "mcheck": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[(m, s, 1.0, k)
                   for (m, s) in [("tio2", "sio2"), ("si3n4", "sio2"), ("gan", "al2o3")]
                   for k in ("prop", "pb")] + [("tio2", "sio2", 0.8, "pb")],
    ),
    # Substrate/period control (#36): GaN and TiO2 have nearly the same index but
    # different eta_PM plateaus in "full". Swap their substrates; the period and fill
    # range follow the substrate, so TiO2 on Al2O3 gets GaN's P = 250 nm and GaN on
    # SiO2 gets TiO2's P = 300 nm. Same settings as "full" for a like-for-like compare.
    "control": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[(m, s, 1.0, k)
                   for (m, s) in [("tio2", "al2o3"), ("gan", "sio2")]
                   for k in ("prop", "pb")],
    ),
    # M-convergence of the worst PB libraries (mock review #3, physics referee; exploratory):
    # run with --M 10 at 7 band points and compare against "full" (M = 6, 7 points), as mcheck.
    "mcheck2": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.2, "pb"), ("tio2", "sio2", 1.5, "pb"), ("gan", "al2o3", 1.5, "pb")],
    ),
    # Pre-registered test B+C (#57): period P and minimum feature w as levers.
    # TiO2 prop on fused silica, H = 1.0, M = 10. Each entry carries (P, w) as an
    # override: the period is NOT chosen by the period rule, and w is both the
    # minimum feature and the minimum gap, so the fill range is [w/P, 1 - w/P].
    # P <= 300 nm keeps every substrate order evanescent on silica.
    "pw": dict(
        band=(0.470, 0.670), n_band=7, M=10, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.0, "prop", P, w)
                   for (P, w) in [(0.30, 0.04), (0.25, 0.05), (0.30, 0.10), (0.20, 0.06)]],
    ),
    # Pre-registered test A (#57): shape families at TiO2 P = 300, w = 60, H = 1.0, prop,
    # M = 10 (as the TiO2 prop reference, full-M10). "holes": square + circular air holes
    # in a TiO2 film (hole size = fill; wall = P(1 - fill) >= w). "cross": MetaShape.Cross,
    # arm width 0.5 * fill >= w. Pillars-only is the existing full-M10 library; the union
    # is the merged atom set of the three libraries (atoms are filtered independently).
    "shapes": dict(
        band=(0.470, 0.670), n_band=7, M=10, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.0, k, 0.30, 0.06) for k in ("holes", "cross")],
    ),
    # Round-2 pre-registered tests (model/predict2.py, tag r1-prereg-v2), split by Fourier
    # order (TiO2 prop at M = 10 like every quoted TiO2 prop library; the rest at M = 6).
    # Measured at 13 band points: run with --n-band 13.
    "round2m10": dict(
        band=(0.470, 0.670), n_band=7, M=10, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.0, "prop", 0.25, 0.06),     # R2-1
                   ("tio2", "al2o3", 1.0, "prop", 0.25, 0.06),    # R2-2
                   ("tio2", "sio2", 0.6, "prop", 0.30, 0.04)],    # R2-5
    ),
    "round2m6": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("si3n4", "sio2", 1.2, "prop", 0.25, 0.06),    # R2-3
                   ("gan", "al2o3", 0.8, "prop", 0.20, 0.06),     # R2-4
                   ("tio2", "sio2", 0.7, "pb", 0.30, 0.06),       # R2-6
                   ("si3n4", "sio2", 1.3, "pb", 0.30, 0.06)],     # R2-7
    ),
    # Round-3 pre-registered tests (model/predict3.py, tag r1-prereg-v3), measured at 13 band
    # points (run with --n-band 13). Breaks the dev set's material-period-substrate tie.
    "round3m6": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("gan", "sio2", 1.2, "prop", 0.30, 0.06),      # R3-1
                   ("si3n4", "sio2", 1.0, "prop", 0.20, 0.06),    # R3-2
                   ("gan", "sio2", 0.8, "pb", 0.30, 0.06),        # R3-3
                   ("tio2", "sio2", 1.0, "pb", 0.25, 0.06),       # R3-4
                   ("tio2", "sio2", 0.9, "pb", 0.30, 0.06),       # R3-5
                   ("tio2", "sio2", 1.1, "pb", 0.30, 0.06)],      # R3-6
    ),
    # Round-4 pre-registered test (model/predict4.py, tag r1-prereg-v4): PB spans off the development
    # periods (mock review #4, M1/M2). Run with --n-band 13.
    "round4": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 0.8, "pb", 0.25, 0.06),       # R4-1
                   ("tio2", "sio2", 1.2, "pb", 0.25, 0.06),       # R4-2
                   ("tio2", "sio2", 1.0, "pb", 0.20, 0.06),       # R4-3
                   ("si3n4", "sio2", 1.3, "pb", 0.25, 0.06),      # R4-4
                   ("gan", "al2o3", 1.0, "pb", 0.20, 0.06),       # R4-5
                   ("gan", "sio2", 1.0, "pb", 0.25, 0.06)],       # R4-6
    ),
    "round5": dict(
        band=(0.470, 0.670), n_band=7, M=6, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.3, "pb", 0.30, 0.06),       # R5-1
                   ("tio2", "sio2", 1.4, "pb", 0.30, 0.06),       # R5-2
                   ("gan", "sio2", 1.0, "pb", 0.30, 0.06),        # R5-3
                   ("gan", "sio2", 1.2, "pb", 0.30, 0.06),        # R5-4
                   ("tio2", "sio2", 1.0, "pb", 0.22, 0.06),       # R5-5
                   ("tio2", "sio2", 1.0, "pb", 0.28, 0.06),       # R5-6
                   ("si3n4", "sio2", 1.3, "pb", 0.22, 0.06),      # R5-7
                   ("si3n4", "sio2", 1.3, "pb", 0.28, 0.06)],     # R5-8
    ),
    "round3m10": dict(
        band=(0.470, 0.670), n_band=7, M=10, n_fill=12, min_feature_um=0.06,
        min_gap_um=0.06, period_margin=0.95,
        libraries=[("tio2", "sio2", 1.2, "prop", 0.25, 0.06)],    # R3-7
    ),
}


def wavelengths(lo: float, hi: float, n: int) -> list[float]:
    """n wavelengths evenly spaced in lambda over [lo, hi] (um)."""
    return [lo + (hi - lo) * i / (n - 1) for i in range(n)]


def choose_period_um(substrate, lam_min: float, margin: float) -> float:
    """Largest 10-nm-step period with no propagating substrate or air order at lam_min.

    A first substrate order propagates when lambda < P * n_sub (normal incidence),
    and an air order when lambda < P. Take margin * lam_min / max(n_sub, 1) and
    round DOWN to 10 nm.
    """
    n_sub = complex(substrate.index(lam_min)).real
    p = margin * lam_min / max(n_sub, 1.0)
    return math.floor(p * 100.0 + 1e-9) / 100.0


def fill_range(period_um: float, min_feature_um: float, min_gap_um: float) -> tuple[float, float]:
    """(fill_min, fill_max) allowed by the minimum feature and the minimum gap."""
    return min_feature_um / period_um, 1.0 - min_gap_um / period_um


CROSS_ARM = 0.5  # MetaShape.Cross shape_param: arm width / fill (the model's convention)


def build(cel, kind: str, pillar, substrate, period: float, band: list[float],
          lam_c: float, fmin: float, fmax: float, n_fill: int, height: float, M: int):
    """Build one library; returns (library, per-atom amplitude used for the curve).

    kind: "prop" (square + circular pillars), "pb" (rotated rectangles), "holes"
    (square + circular air holes in a film of the pillar material), "cross" (crosses).
    """
    air = cel.materials.air()
    if kind in ("prop", "holes", "cross"):
        fills = [fmin + (fmax - fmin) * i / (n_fill - 1) for i in range(n_fill)]
        shapes = ((cel.MetaShape.Cross,) if kind == "cross"
                  else (cel.MetaShape.Rectangle, cel.MetaShape.Ellipse))
        specs = [cel.MetaAtomSpec(shape, f, f, height, CROSS_ARM)
                 for f in fills for shape in shapes]
        inclusion, film = (air, pillar) if kind == "holes" else (pillar, air)
        lib = cel.build_dispersive_library_from_specs(
            inclusion, film, air, substrate, period, band, lam_c, specs, M)
        return lib, [a.mean_amplitude for a in lib.atoms]
    if kind == "pb":
        lib = cel.build_dispersive_pb_library(
            pillar=pillar, background=air, incident=air, substrate=substrate,
            period_um=period, band_wavelengths_um=band, center_wavelength_um=lam_c,
            fill_min=fmin, fill_max=fmax, n_fills=n_fill, thickness_um=height, M=M)
        return lib, [a.mean_amplitude for a in lib.atoms]
    raise ValueError(f"unknown library kind {kind!r}")


def atom_key(kind: str, a) -> tuple:
    """Geometry key used to match atoms between the N and 2N-1 builds."""
    if kind == "prop":
        return (str(a.shape), round(a.fill_x, 9))
    return (round(a.fill_x, 9), round(a.fill_y, 9))


def span_curve(gd: list[float], amp: list[float], rms=None, square=False) -> list[dict]:
    """Delay span among atoms with amplitude >= each threshold (None if < 2 atoms).

    rms: per-atom phase-fit RMS (rad); if given, each row also has span_rms_cut_fs, the span
    of the atoms that also pass RMS_CUT_RAD. square: compare `amp` against threshold^2
    (use with per-atom mean power, so row t means power >= t^2).
    """
    out = []
    for t in THRESHOLDS:
        tt = t * t if square else t
        sel = [g for g, a in zip(gd, amp) if a >= tt]
        row = dict(threshold=tt, n_atoms=len(sel),
                   span_fs=(max(sel) - min(sel)) if len(sel) >= 2 else None)
        if rms is not None:
            cut = [g for g, a, r in zip(gd, amp, rms) if a >= tt and r <= RMS_CUT_RAD]
            row.update(n_atoms_rms_cut=len(cut),
                       span_rms_cut_fs=(max(cut) - min(cut)) if len(cut) >= 2 else None)
        out.append(row)
    return out


def geometry(cel, cfg: dict, entry: tuple) -> tuple[float, float, float, float, float]:
    """(period, fill_min, fill_max, min_feature, min_gap) for a library entry.

    A 4-tuple (material, substrate, height, kind) uses the period rule and the config's
    fabrication limits. A 6-tuple adds (period_um, w_um) overrides: the given period,
    and w as both the minimum feature and the minimum gap.
    """
    sub = entry[1]
    if len(entry) == 6:
        period, w = entry[4], entry[5]
        feat, gap = w, w
    else:
        substrate = cel.materials.by_name(sub)
        period = choose_period_um(substrate, cfg["band"][0], cfg["period_margin"])
        feat, gap = cfg["min_feature_um"], cfg["min_gap_um"]
    fmin, fmax = fill_range(period, feat, gap)
    if entry[3] == "cross":  # arm width = CROSS_ARM * fill must also be >= the min feature
        fmin = max(fmin, feat / (CROSS_ARM * period))
    return period, fmin, fmax, feat, gap


def run_library(cel, cfg: dict, entry: tuple, converge: bool) -> dict:
    mat, sub, height, kind = entry[:4]
    lam_min, lam_max = cfg["band"]
    _, wc, _ = metric.band(lam_min, lam_max)
    lam_c = 2.0 * math.pi * metric.C_UM_PER_FS / wc
    pillar, substrate = cel.materials.by_name(mat), cel.materials.by_name(sub)
    period, fmin, fmax, feat, gap = geometry(cel, cfg, entry)
    n_max = complex(pillar.index(lam_c)).real
    n_sub = complex(substrate.index(lam_min)).real

    t0 = time.time()
    band = wavelengths(lam_min, lam_max, cfg["n_band"])
    lib, amp = build(cel, kind, pillar, substrate, period, band, lam_c, fmin, fmax,
                     cfg["n_fill"], height, cfg["M"])
    gd = [a.group_delay_fs for a in lib.atoms]
    rms = [a.phase_fit_rms_rad for a in lib.atoms]
    pw = [band_power(kind, a) for a in lib.atoms]
    mpow = [sum(p) / len(p) for p in pw]
    curve = span_curve(gd, amp, rms)
    curve_power = span_curve(gd, mpow, rms, square=True)
    t_build = time.time() - t0

    conv = None
    if converge:
        band2 = wavelengths(lam_min, lam_max, 2 * cfg["n_band"] - 1)
        lib2, _ = build(cel, kind, pillar, substrate, period, band2, lam_c, fmin, fmax,
                        cfg["n_fill"], height, cfg["M"])
        gd2 = {atom_key(kind, a): a.group_delay_fs for a in lib2.atoms}
        # Span of the SAME kept atoms with their 2N-1 delays (an atom the finer
        # library drops is reported, not silently matched).
        matched = [gd2.get(atom_key(kind, a)) for a in lib.atoms]
        missing = sum(g is None for g in matched)
        diffs = [abs(g2 - g) for g, g2 in zip(gd, matched) if g2 is not None]
        curve2 = span_curve([g2 if g2 is not None else g for g, g2 in zip(gd, matched)], amp)
        conv = dict(n_band=len(band2), max_atom_gd_change_fs=max(diffs) if diffs else None,
                    atoms_dropped_by_finer_band=missing,
                    span_change_fs=[None if (c1["span_fs"] is None or c2["span_fs"] is None)
                                    else c2["span_fs"] - c1["span_fs"]
                                    for c1, c2 in zip(curve, curve2)])

    for c in curve + curve_power:
        s = c["span_fs"]
        if s is None:
            continue
        c["eta_dl"] = metric.eta_dl(s, height, n_max, 1.0)
        c["eta_pm"] = metric.eta_pm(s, height, n_max, 1.0, lam_min, lam_max)
        c["d_lib_um"] = metric.achievable_diameter_um(s, FOCAL_UM)

    return dict(
        material=mat, substrate=sub, height_um=height, kind=kind,
        band_um=[lam_min, lam_max], n_band=cfg["n_band"], M=cfg["M"],
        period_um=period, period_over_cutoff=period * n_sub / lam_min,
        fill_range=[fmin, fmax], min_feature_um=feat,
        min_gap_um=gap, period_override=len(entry) == 6, n_fill=cfg["n_fill"],
        n_max=n_max, lam_c_um=lam_c, focal_um=FOCAL_UM,
        delay_line_fs=metric.delay_line_fs(height, n_max, 1.0),
        tucker_bound_fs=metric.tucker_bound_fs(height, n_max, 1.0, lam_min, lam_max),
        n_atoms=len(lib.atoms), refined_samples=sum(a.n_refined_samples for a in lib.atoms),
        atoms=[dict(gd_fs=a.group_delay_fs, amp=m, power=mp, power_band=p,
                    fill_x=a.fill_x, fill_y=a.fill_y,
                    shape=str(getattr(a, "shape", "pb")).split(".")[-1],
                    fit_rms_rad=a.phase_fit_rms_rad, n_refined=a.n_refined_samples)
               for a, m, mp, p in zip(lib.atoms, amp, mpow, pw)],
        curve=curve, curve_power=curve_power, convergence=conv, build_s=t_build, total_s=time.time() - t0,
    )


def key_of(entry: tuple) -> str:
    mat, sub, h, kind = entry[:4]
    key = f"{kind}-{mat}-on-{sub}-H{h:.2f}"
    if len(entry) == 6:
        key += f"-P{entry[4] * 1000:.0f}-w{entry[5] * 1000:.0f}"
    return key


def config_of(args) -> tuple[dict, Path]:
    """The config (with any --M override) and its result directory."""
    cfg = dict(CONFIGS[args.config])
    name = args.config
    if getattr(args, "M", None):
        cfg["M"] = args.M
        name = f"{args.config}-M{args.M}"
    if getattr(args, "n_band", None):
        cfg["n_band"] = args.n_band
        name += f"-B{args.n_band}"
    return cfg, Path(args.out) / name


def cmd_run(args) -> int:
    import celeris as cel
    if not hasattr(cel.DispersiveAtom, "n_refined_samples"):
        print("this celeris build has no refined band unwrap (#21); rebuild from main",
              file=sys.stderr)
        return 2
    cfg, out = config_of(args)
    if not args.dry_run:
        out.mkdir(parents=True, exist_ok=True)
    for entry in cfg["libraries"]:
        if args.only and not re.search(args.only, key_of(entry)):
            continue
        path = out / (key_of(entry) + ".json")
        if args.dry_run:
            period, fmin, fmax, feat, gap = geometry(cel, cfg, entry)
            n_sub = complex(cel.materials.by_name(entry[1]).index(cfg["band"][0])).real
            print(f"{path.name}: P={period*1000:.0f} nm (P n_sub/lam_min = "
                  f"{period * n_sub / cfg['band'][0]:.3f}), feature {feat*1000:.0f} nm, "
                  f"gap {gap*1000:.0f} nm, fill {fmin:.3f}-{fmax:.3f}, M={cfg['M']}, "
                  f"{cfg['n_fill']} fills, {cfg['n_band']} band points")
            continue
        if path.exists() and not args.force:
            print(f"skip {path.name} (exists)")
            continue
        res = run_library(cel, cfg, entry, converge=not args.no_converge)
        path.write_text(json.dumps(res, indent=1))
        c0 = res["curve"][0]
        print(f"{path.name}: P={res['period_um']*1000:.0f} nm, {res['n_atoms']} atoms, "
              f"span@{c0['threshold']:.2f} = {c0['span_fs'] or float('nan'):.2f} fs, "
              f"eta_PM {c0.get('eta_pm', float('nan')):.3f}  [{res['total_s']:.0f} s]",
              flush=True)
    return 0


def cmd_report(args) -> int:
    _, out = config_of(args)
    files = sorted(out.glob("*.json"))
    if not files:
        print(f"no results in {out}")
        return 1
    print(f"{'library':40s} {'P nm':>5s} {'atoms':>5s} {'thr':>4s} {'span fs':>8s} "
          f"{'eta_DL':>7s} {'eta_PM':>7s} {'D_lib um':>8s} {'dspan(2N-1)':>11s} "
          f"{'rms<=' + str(RMS_CUT_RAD):>9s}")
    print("  (thr = mean |t| or |a_cross|; rms column = span of the same atoms with phase-fit "
          f"RMS <= {RMS_CUT_RAD} rad)")
    for f in files:
        r = json.loads(f.read_text())
        conv = r["convergence"]
        for i, c in enumerate(r["curve"]):
            if c["span_fs"] is None:
                continue
            ds = conv["span_change_fs"][i] if conv else None
            cut = [a["gd_fs"] for a in r["atoms"]
                   if a["amp"] >= c["threshold"] and a["fit_rms_rad"] <= RMS_CUT_RAD]
            sc = f"{max(cut) - min(cut):.2f}" if len(cut) >= 2 else "-"
            flag = "  <-- eta_PM > 1: investigate" if c.get("eta_pm", 0) > 1 else ""
            print(f"{f.stem if i == 0 else '':40s} {r['period_um']*1000:5.0f} {c['n_atoms']:5d} "
                  f"{c['threshold']:4.2f} {c['span_fs']:8.2f} {c['eta_dl']:7.3f} "
                  f"{c['eta_pm']:7.3f} {c['d_lib_um']:8.1f} "
                  f"{'' if ds is None else f'{ds:+.2f}':>11s} {sc:>9s}{flag}")
        if "curve_power" in r:
            print(f"{'':40s} power efficiency (mean |t|^2 or |a_cross|^2) >= thr:")
            for c in r["curve_power"]:
                if c["span_fs"] is not None:
                    sc = c.get("span_rms_cut_fs")
                    print(f"{'':40s} {'':5s} {c['n_atoms']:5d} {c['threshold']:4.2f} "
                          f"{c['span_fs']:8.2f} {c['eta_dl']:7.3f} {c['eta_pm']:7.3f} "
                          f"{c['d_lib_um']:8.1f} {'':11s} {'-' if sc is None else f'{sc:.2f}':>9s}")
    return 0


def cmd_compare(args) -> int:
    """Span change of each library in result dir B against the same library in A."""
    a_dir, b_dir = Path(args.out) / args.a, Path(args.out) / args.b
    rows = 0
    print(f"{'library':32s} {'thr':>4s} {args.a + ' fs':>12s} {args.b + ' fs':>14s} {'change':>7s}")
    for pb in sorted(b_dir.glob("*.json")):
        pa = a_dir / pb.name
        if not pa.exists():
            print(f"{pb.stem:32s} (not in {args.a})")
            continue
        ra, rb = json.loads(pa.read_text()), json.loads(pb.read_text())
        for i, (ca, cb) in enumerate(zip(ra["curve"], rb["curve"])):
            if ca["span_fs"] is None or cb["span_fs"] is None:
                continue
            print(f"{pb.stem if i == 0 else '':32s} {ca['threshold']:4.2f} "
                  f"{ca['span_fs']:12.2f} {cb['span_fs']:14.2f} "
                  f"{cb['span_fs'] - ca['span_fs']:+7.2f}")
            rows += 1
    return 0 if rows else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "report"):
        p = sub.add_parser(name)
        p.add_argument("--config", choices=sorted(CONFIGS), default="smoke")
        p.add_argument("--out", default=str(HERE / "out"))
        p.add_argument("--M", type=int, default=None,
                       help="override the config's Fourier order (results go to <config>-M<M>)")
        p.add_argument("--n-band", type=int, default=None,
                       help="override the band samples (results go to <config>[-M<M>]-B<n>)")
        if name == "run":
            p.add_argument("--force", action="store_true", help="recompute existing results")
            p.add_argument("--only", default=None,
                           help="regex on the library key, e.g. '^prop-|pb-tio2-on-sio2-H1.00'")
            p.add_argument("--dry-run", action="store_true",
                           help="print each library's period and fill range; solve nothing")
            p.add_argument("--no-converge", action="store_true",
                           help="skip the 2N-1 band-point rebuild")
    p = sub.add_parser("compare", help="span change between two result directories")
    p.add_argument("a", help="reference result directory name, e.g. full")
    p.add_argument("b", help="result directory to compare, e.g. mcheck-M8")
    p.add_argument("--out", default=str(HERE / "out"))
    args = ap.parse_args()
    return {"run": cmd_run, "report": cmd_report, "compare": cmd_compare}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
