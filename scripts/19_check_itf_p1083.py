#!/usr/bin/env python3
"""Sucht in der Datei der nicht zugeordneten Einzelmeldungen des Minor Planet
Center (ITF) nach Beobachtungen, die zur Bahn eines der fernen Objekte passen.

Braucht die Astrometrie aus 18_distance_p1083.py und itf.txt.gz
(https://minorplanetcenter.net/iau/ITF/itf.txt.gz) als erstes Argument.
Bahn: Zweikoerperproblem, Radialgeschwindigkeit unbekannt (-3, 0, +3 km/s)."""
import datetime as dt
import gzip
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("dist", ROOT / "scripts" / "18_distance_p1083.py")
argv, sys.argv = sys.argv, sys.argv[:1]
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)

# Meldungen aus +-90 Tagen im Umkreis von 2 Grad lesen.
epoch = dt.datetime(1858, 11, 17)
rows = []
for raw in gzip.open(argv[1], "rt", errors="replace"):
    if raw[15:22] not in ("2026 07", "2026 08", "2026 09", "2026 10", "2026 11", "2026 12"):
        continue
    try:
        y, m, d = raw[15:32].split()
        h, mi, s = raw[32:44].split()
        dd, dm, ds = raw[45:56].split()
        ra = (int(h) + int(mi) / 60 + float(s) / 3600) * 15
        dec = (-1 if raw[44] == "-" else 1) * (int(dd) + int(dm) / 60 + float(ds) / 3600)
    except ValueError:
        continue
    if abs(dec + 19.9) < 2 and abs(ra - 303.2) * 0.94 < 2:
        mjd = (dt.datetime(int(y), int(m), 1) - epoch).total_seconds() / 86400 + float(d) - 1
        rows.append((mjd, ra, dec, raw[:14].strip(), raw[77:80]))
print(f"{len(rows)} Meldungen innerhalb 2 Grad, Juli-Dez 2026")
itf = pd.DataFrame(rows, columns=["mjd", "ra", "dec", "name", "station"])

days = Time(itf.mjd.to_numpy(), format="mjd", scale="utc")
earth = get_body_barycentric("earth", days).xyz.to_value("km").T


def closest(det: str, num: int, dist_au: float):
    """Kleinster Abstand jeder Meldung zur Bahn dieses Objekts (Bogensek.)."""
    p = pd.read_csv(ROOT / "data" / f"roman_p1083_astrometry_{det}.csv").query("object == @num")
    dist = dist_au * D.AU
    t0, ra0, dec0 = p.mjd.median(), p.ra.median(), p.dec.median()
    dt_s = (p.mjd.to_numpy() - t0) * 86400
    obs = p[["obs_x", "obs_y", "obs_z"]].to_numpy()
    o0 = np.array([np.interp(t0, p.mjd, obs[:, k]) for k in range(3)])
    mx, my = D.plane(p.ra.to_numpy(), p.dec.to_numpy(), ra0, dec0)

    def state(q, rdot):
        ra, dec = np.radians(D.unplane(q[0], q[1], ra0, dec0))
        X0 = o0 + dist * np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
        rh = X0 - D.sun(t0)
        rhat = rh / np.linalg.norm(rh)
        e1 = np.cross([0, 0, 1], rhat)
        e1 /= np.linalg.norm(e1)
        return X0, q[2] * e1 + q[3] * np.cross(rhat, e1) + rdot * rhat

    def residual(q, rdot):
        X0, V = state(q, rdot)
        rh = X0 - D.sun(t0)
        X = X0 + np.outer(dt_s, V) - 0.5 * np.outer(dt_s**2, D.GM_SUN * rh / np.linalg.norm(rh) ** 3)
        d = X - obs
        d -= np.outer(np.linalg.norm(d, axis=1) / 299792.458, V)
        d /= np.linalg.norm(d, axis=1)[:, None]
        x, y = D.plane(np.degrees(np.arctan2(d[:, 1], d[:, 0])), np.degrees(np.arcsin(d[:, 2])), ra0, dec0)
        return np.r_[x - mx, y - my] / 0.008

    def rhs(_, s):
        return np.r_[s[3:], -D.GM_SUN * s[:3] / np.linalg.norm(s[:3]) ** 3]

    best = np.full(len(itf), np.inf)
    for rdot in (-3.0, 0.0, 3.0):
        q = least_squares(residual, [0, 0, 0, 0], args=(rdot,), x_scale=[1, 1, 5, 5]).x
        X0, V = state(q, rdot)
        start = np.r_[X0 - D.sun(t0), V]

        for sign in (-1, 1):
            sel = np.where(sign * (itf.mjd - t0) > 0)[0]
            if not len(sel):
                continue
            t = (itf.mjd.to_numpy()[sel] - t0) * 86400
            sol = solve_ivp(rhs, (0, sign * np.abs(t).max()), start, dense_output=True, rtol=1e-10, atol=1e-3)
            X = sol.sol(t)[:3].T + D.sun(t0)  # Bewegung der Sonne um den Schwerpunkt vernachlaessigt
            d = X - earth[sel]
            d /= np.linalg.norm(d, axis=1)[:, None]
            ra, dec = np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 360, np.degrees(np.arcsin(d[:, 2]))
            sep = np.hypot((itf.ra.to_numpy()[sel] - ra) * np.cos(np.radians(dec)), itf.dec.to_numpy()[sel] - dec) * 3600
            best[sel] = np.minimum(best[sel], sep)

    return best, itf.mjd - t0


rows = []
for o in pd.read_csv(ROOT / "data" / "roman_p1083_distant_objects.csv").itertuples():
    sep, dd = closest(o.detektor, o.object, o.dist_au)
    near10, near90 = dd.abs() < 10, dd.abs() < 90
    rows.append({"detektor": o.detektor, "object": o.object, "meldungen_10d": int(near10.sum()),
                 "treffer_10d_60as": int((near10 & (sep < 60)).sum()), "kleinster_abstand_10d": sep[near10].min(),
                 "meldungen_90d": int(near90.sum()), "treffer_90d_600as": int((near90 & (sep < 600)).sum()),
                 "kleinster_abstand_90d": sep[near90].min()})
table = pd.DataFrame(rows)
table.to_csv(ROOT / "data" / "roman_p1083_itf_check.csv", index=False)
print(table.round(0).to_string(index=False))
