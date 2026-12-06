"""Statistics for the 36 libraries after referee review #1 (exploratory, 2026-12-06).
Fully predictive estimator (BLOCHf) as headline; R2 on span/H; bootstrap CIs; the trivial
in-sample baseline span = a(material, kind) * H; out-of-sample period controls."""
import numpy as np
import g1_baselines as G

rng = np.random.default_rng(20261206)
rec = G.records()
full = [r for r in rec if r["cfg"] == "full"]
ctrl = [r for r in rec if r["cfg"] == "control"]
y = np.array([r["meas"] for r in full]); H = np.array([r["H"] for r in full])


def stats(p, y, H):
    e = p - y
    r2 = 1 - np.sum(e**2) / np.sum((y - y.mean())**2)
    yh, ph = y / H, p / H
    r2h = 1 - np.sum((ph - yh)**2) / np.sum((yh - yh.mean())**2)
    return np.sqrt(np.mean(e**2)), r2, r2h, 100 * np.mean(np.abs(e) / y), np.mean(e)


def boot(col_a, col_b=None, n=10000):
    pa = np.array([r[col_a] for r in full]); pb = None if col_b is None else np.array([r[col_b] for r in full])
    out = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        ra = np.sqrt(np.mean((pa[i] - y[i])**2))
        out.append(ra if pb is None else np.sqrt(np.mean((pb[i] - y[i])**2)) - ra)
    return np.percentile(out, [2.5, 97.5])


print(f"{'estimator':34s} {'RMS fs':>7s} {'R2':>6s} {'R2(span/H)':>10s} {'MAPE':>6s} {'bias':>6s}  RMS 95% CI")
for col, name in (("BLOCHf", "Bloch, fully predictive (headline)"), ("BLOCH", "Bloch, RCWA-kept atoms"),
                  ("KHAL", "bulk n_g [Khalilian]"), ("REN", "Bloch phase index [Ren]"), ("DLph", "phase delay line")):
    p = np.array([r[col] for r in full]); s = stats(p, y, H); ci = boot(col)
    print(f"{name:34s} {s[0]:7.2f} {s[1]:6.2f} {s[2]:10.2f} {s[3]:5.0f}% {s[4]:+6.2f}  [{ci[0]:.2f}, {ci[1]:.2f}]")
ci = boot("BLOCHf", "KHAL")
print(f"RMS(bulk) - RMS(Bloch fully predictive): 95% CI [{ci[0]:.2f}, {ci[1]:.2f}] fs")

# Trivial in-sample baseline: span = a(material, kind) * H, a by least squares (6 parameters)
groups = sorted({(r["mat"], r["kind"]) for r in full})
a = {}
for g in groups:
    sel = [r for r in full if (r["mat"], r["kind"]) == g]
    hh = np.array([r["H"] for r in sel]); yy = np.array([r["meas"] for r in sel])
    a[g] = float(np.dot(hh, yy) / np.dot(hh, hh))
p = np.array([a[(r["mat"], r["kind"])] * r["H"] for r in full])
print(f"{'a(mat,kind)*H, 6 fitted params':34s} {np.sqrt(np.mean((p-y)**2)):7.2f}  (in-sample)")
# Out of sample: the period controls (substrate swap changes P at fixed mat/kind/H)
print("Period controls (out of sample for a*H, which cannot see P): measured vs a*H vs Bloch-free")
for r in ctrl:
    print(f"  {r['kind']}-{r['mat']}/{r['sub']} P{r['P']*1000:.0f}: RCWA {r['meas']:.2f}  a*H {a[(r['mat'], r['kind'])]*r['H']:.2f}  "
          f"Bloch-free {r['BLOCHf']:.2f}")
