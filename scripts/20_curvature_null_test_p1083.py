#!/usr/bin/env python3
"""Gegenprobe zur Entfernung von Objekt 13 (WFI01): Zeigen unbewegte, aehnlich
schwache Sterne eine scheinbare Bahnkruemmung? Die Kruemmung (quadratischer
Term in der Zeit) traegt die Entfernungsinformation; systematische Fehler der
Astrometrie (etwa je Filter verschiedene Versaetze) wuerden auch Sterne treffen.

Vergleich: kuenstliche Zeitreihen an den Sternpositionen gegen die Messpunkte
von Objekt 13 zu denselben Zeiten."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1083"

p = pd.read_csv(ROOT / "data" / "roman_p1083_astrometry_wfi01.csv").query("object == 13")
ra0, dec0 = p.ra.median(), p.dec.median()
cosd = np.cos(np.radians(dec0))


def local(t):
    return np.c_[(t.ra - ra0) * cosd * 3600, (t.dec - dec0) * 3600]


def quad(h, v):
    """Quadratischer Koeffizient in mas/h^2 mit einmaliger Ausreisserkappung."""
    keep = np.ones(len(h), bool)
    for _ in range(3):
        c = np.polyfit(h[keep], v[keep], 2)
        r = v - np.polyval(c, h)
        keep = np.abs(r - np.median(r)) < 4 * 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-9
    return c[0] * 1000


frames = []
for path in WORK.glob("r0108301*_wfi01_*.csv"):
    t = pd.read_csv(path)
    t = t[np.hypot(*local(t).T) < 150]
    frames.append((t.mjd.iloc[0], t))
frames = [t for _, t in sorted(frames, key=lambda f: f[0])]
ref = frames[len(frames) - 20]
bright = ref[(ref.elongation < 1.25) & (ref.area > 15)].nlargest(60, "flux")
faint = ref[(ref.elongation < 1.3) & ref.area.between(7, 30)].nsmallest(10000, "flux")
faint = faint[faint.flux.between(faint.flux.quantile(0.3), faint.flux.quantile(0.9))]
stars = faint.sample(min(400, len(faint)), random_state=1)

series = [[] for _ in range(len(stars))]
for t in frames:
    xy = local(t)
    tree = cKDTree(xy)
    d, j = tree.query(local(bright), distance_upper_bound=0.3)
    ok = np.isfinite(d)
    shift = np.median(xy[j[ok]] - local(bright)[ok], axis=0)
    d, j = tree.query(local(stars) + shift, distance_upper_bound=0.15)
    for i in np.where(np.isfinite(d))[0]:
        series[i].append((t.mjd.iloc[0], *(xy[j[i]] - shift)))

h0 = p.mjd.median()
q = []
for s in series:
    if len(s) > 80:
        s = np.array(s)
        h = (s[:, 0] - h0) * 24
        q.append((quad(h, s[:, 1]), quad(h, s[:, 2]), np.std(s[:, 1])))
q = np.array(q)
h = (p.mjd.to_numpy() - h0) * 24
xy = local(p)
print(f"{len(q)} Sterne; Streuung je Bild (Median): {np.median(q[:, 2]) * 1000:.1f} mas")
for k, name in enumerate(("Ost", "Nord")):
    med, scat = np.median(q[:, k]), 1.4826 * np.median(np.abs(q[:, k] - np.median(q[:, k])))
    print(f"{name}: Sterne {med:+.3f} +- {scat:.3f} mas/h^2   Objekt 13: {quad(h, xy[:, k]):+.3f} mas/h^2")
