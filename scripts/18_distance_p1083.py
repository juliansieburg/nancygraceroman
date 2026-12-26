#!/usr/bin/env python3
"""Praezisionsastrometrie und Entfernung fuer Objekte eines Detektors.

Aufruf: 18_distance_p1083.py [detektor objektnummer ...]

1. Je Bild die Position im Differenzbild anpassen (Strichmodell), relativ zu
   benachbarten Sternen; Nullpunkt und Massstab an Gaia DR3 gebunden.
2. Entfernung aus der Kruemmung der scheinbaren Bahn: Der Beobachter
   beschleunigt (Umlauf um die Sonne), ein nahes Objekt zeigt das staerker als
   ein fernes. Pruefung der Methode an bekannten Asteroiden (JPL-Bahnen).

Annahme: kein radialer Geschwindigkeitsanteil des Objekts relativ zur Sonne.
"""
import json
import os
import pickle
import sys
import warnings
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.coordinates import SkyCoord, get_body_barycentric  # noqa: E402
from astropy.time import Time  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402
from astroquery.vizier import Vizier  # noqa: E402
from scipy.ndimage import shift as subshift  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1083"
DET = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
NUMBERS = [int(a) for a in sys.argv[2:]] or [13, 0, 2, 7, 9]
CACHE = WORK / f"astrometry_cache_{DET}_{'_'.join(map(str, NUMBERS))}.pkl"
OUT_POS = ROOT / "data" / f"roman_p1083_astrometry_{DET}.csv"
OUT_DIST = ROOT / "data" / f"roman_p1083_distance_fit_{DET}.csv"
CROSSMATCH = ROOT / "data" / f"roman_p1083_crossmatch_{DET}.csv"
HALF, SHALF, EXPTIME = 40, 9, 294.11
AU, GM_SUN = 1.495978707e8, 1.32712440018e11
ARCSEC = 206264.806


def fetch(obs_id):
    path = WORK / f"astro_{obs_id}_cal.asdf"
    name = f"{obs_id}_cal.asdf"
    for _ in range(3):
        try:
            status, _, _ = MastMissions(mission="roman").download_file(name, local_path=str(path))
            if status == "COMPLETE":
                return path
        except Exception as exc:  # noqa: BLE001
            print(exc, flush=True)
        time.sleep(5)
    raise RuntimeError(obs_id)


def plane(ra, dec, ra0, dec0):
    """Gnomonische Projektion in Bogensekunden (Ost, Nord)."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    x = np.cos(dec) * np.sin(ra - ra0) / cosc
    y = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return x * ARCSEC, y * ARCSEC


def unplane(x, y, ra0, dec0):
    ra0r, dec0r = np.radians(ra0), np.radians(dec0)
    x, y = x / ARCSEC, y / ARCSEC
    den = np.cos(dec0r) - y * np.sin(dec0r)
    ra = ra0r + np.arctan2(x, den)
    dec = np.arctan2(np.sin(dec0r) + y * np.cos(dec0r), np.hypot(x, den))
    return np.degrees(ra), np.degrees(dec)


def gauss_fit(cut, x0, y0, sigma, trail=(0.0, 0.0), free_sigma=False):
    """Punktquelle (ggf. als Strich) anpassen; liefert x, y, Fluss, SNR, Fehler, Breite."""
    h = cut.shape[0] // 2
    yy, xx = np.mgrid[-h : h + 1, -h : h + 1].astype(float)
    use = np.hypot(xx - x0, yy - y0) <= 3.5 * sigma + np.hypot(*trail) / 2
    noise = 1.4826 * np.nanmedian(np.abs(cut - np.nanmedian(cut)))
    steps = np.linspace(-0.5, 0.5, 7)

    def model(p):
        s = p[4] if free_sigma else sigma
        m = sum(np.exp(-((xx - p[0] - k * trail[0]) ** 2 + (yy - p[1] - k * trail[1]) ** 2) / (2 * s * s)) for k in steps)
        return p[2] * m[use] / len(steps) + p[3]

    start = [x0, y0, max(np.nanmax(cut[use]), noise), 0.0] + ([sigma] if free_sigma else [])
    res = least_squares(lambda p: (model(p) - np.nan_to_num(cut[use])) / noise, start, loss="soft_l1")
    cov = np.linalg.pinv(res.jac.T @ res.jac)
    snr = res.x[2] / np.sqrt(abs(cov[2, 2]))
    err = np.sqrt(abs(np.diag(cov))[:2])
    return res.x[0], res.x[1], res.x[2], snr, err, (abs(res.x[4]) if free_sigma else sigma)


def targets() -> dict:
    """Objektnummer -> Name eines bekannten Koerpers oder None."""
    known = pd.read_csv(CROSSMATCH).set_index("object").known_name
    return {n: (str(known[n]).split("(")[0].strip() or str(known[n]).strip(" ()")) if isinstance(known[n], str) else None for n in NUMBERS}


def collect():
    """Ausschnitte um Objekte und Referenzsterne aus allen Bildern holen."""
    objects = pd.read_csv(CROSSMATCH).set_index("object")
    frames = []
    for path in WORK.glob(f"r0108301*_{DET}_*.csv"):
        head = pd.read_csv(path, usecols=["mjd", "filter"], nrows=1)
        frames.append((head.mjd[0], head["filter"][0], path.stem))
    frames = sorted(frames)

    ref_id = next(f[2] for f in frames if f[1] == "F158")
    path = fetch(ref_id)
    dm = open_roman_asdf(path)
    wcs = dm.meta.wcs
    cat = pd.read_csv(WORK / f"{ref_id}.csv")

    # Pixelmitte je Objekt: Lage zur mittleren Zeit; dazu lokale Abbildung Pixel -> Himmel.
    setup = {}
    for num in NUMBERS:
        o = objects.loc[num]
        d = plane(cat.ra.to_numpy(), cat.dec.to_numpy(), o.ra_mid, o.dec_mid)
        near = np.hypot(*d) < 120
        design = np.c_[d[0][near], d[1][near], np.ones(near.sum())]
        ax = np.linalg.lstsq(design, cat.x[near], rcond=None)[0]
        ay = np.linalg.lstsq(design, cat.y[near], rcond=None)[0]
        stars = cat[near & (cat.elongation < 1.25) & (cat.area > 15) & (cat.peak < np.quantile(cat.peak, 0.995))]
        stars = stars.nlargest(40, "flux")
        gx, gy = np.meshgrid(np.linspace(ax[2] - 1100, ax[2] + 1100, 23), np.linspace(ay[2] - 1100, ay[2] + 1100, 23))
        sra, sdec = wcs(gx.ravel(), gy.ravel(), with_bounding_box=False)
        tx, ty = plane(np.asarray(sra), np.asarray(sdec), o.ra_mid, o.dec_mid)
        px = np.c_[np.ones(gx.size), gx.ravel(), gy.ravel(), gx.ravel() ** 2, gx.ravel() * gy.ravel(), gy.ravel() ** 2]
        setup[num] = {
            "center": (int(round(ax[2])), int(round(ay[2]))), "ax": ax, "ay": ay,
            "stars": stars[["x", "y"]].to_numpy(),
            "cx": np.linalg.lstsq(px, tx, rcond=None)[0], "cy": np.linalg.lstsq(px, ty, rcond=None)[0],
        }
    del dm
    os.remove(path)

    def one(frame):
        mjd, filt, obs_id = frame
        p = fetch(obs_id)
        try:
            dm = open_roman_asdf(p)
            data = np.array(dm.data, dtype=np.float32)
            eph = dm.meta.ephemeris
            obs = np.array([eph["spatial_x"], eph["spatial_y"], eph["spatial_z"]], float)
            vel = np.array([eph["velocity_x"], eph["velocity_y"], eph["velocity_z"]], float)
            obs = obs + vel * (mjd - float(eph["time"])) * 86400
        finally:
            os.remove(p)
        data -= np.nanmedian(data)
        out = {"mjd": mjd, "filt": filt, "obs": obs}
        for num, s in setup.items():
            o = objects.loc[num]
            h = (mjd - o.mjd_mid) * 24
            vu = o.speed_arcsec_per_hour * np.sin(np.radians(o.pa_deg))
            vv = o.speed_arcsec_per_hour * np.cos(np.radians(o.pa_deg))
            x = s["ax"][0] * vu * h + s["ax"][1] * vv * h + s["ax"][2]
            y = s["ay"][0] * vu * h + s["ay"][1] * vv * h + s["ay"][2]
            xi, yi = int(round(x)), int(round(y))
            if not (HALF <= xi < 4088 - HALF and HALF <= yi < 4088 - HALF):
                continue
            stars = []
            for sx, sy in s["stars"]:
                i, j = int(round(sx)), int(round(sy))
                if SHALF <= i < 4088 - SHALF and SHALF <= j < 4088 - SHALF:
                    cut = data[j - SHALF : j + SHALF + 1, i - SHALF : i + SHALF + 1]
                    fx, fy, _, snr, _, width = gauss_fit(cut, sx - i, sy - j, 0.9, free_sigma=True)
                    if snr > 20 and np.hypot(fx - (sx - i), fy - (sy - j)) < 2:
                        stars.append((i + fx - sx, j + fy - sy, width))
            if len(stars) < 5:
                continue
            stars = np.array(stars)
            out[num] = {
                "cut": data[yi - HALF : yi + HALF + 1, xi - HALF : xi + HALF + 1].copy(),
                "corner": (xi, yi), "pred": (x - xi, y - yi),
                "shift": np.median(stars[:, :2], axis=0), "sigma": float(np.median(stars[:, 2])),
                "nstar": len(stars),
                "vpix": (s["ax"][0] * vu + s["ax"][1] * vv, s["ay"][0] * vu + s["ay"][1] * vv),
            }
        return out

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(one, frames))
    return objects, setup, sorted(results, key=lambda r: r["mjd"])


def gaia_correction(setup, objects):
    """Affine Korrektur WCS -> Gaia DR3 (auf die Aufnahmezeit fortgeschrieben) je Objekt."""
    out = {}
    for num, s in setup.items():
        o = objects.loc[num]
        g = Vizier(columns=["RA_ICRS", "DE_ICRS", "pmRA", "pmDE", "Gmag"], row_limit=-1).query_region(
            SkyCoord(o.ra_mid * u.deg, o.dec_mid * u.deg), radius=140 * u.arcsec, catalog="I/355/gaiadr3")[0]
        g = g.to_pandas().dropna()
        years = Time(o.mjd_mid, format="mjd").jyear - 2016.0
        gra = g.RA_ICRS + g.pmRA / 3.6e6 * years / np.cos(np.radians(g.DE_ICRS))
        gdec = g.DE_ICRS + g.pmDE / 3.6e6 * years
        gx, gy = plane(gra.to_numpy(), gdec.to_numpy(), o.ra_mid, o.dec_mid)
        x, y = s["stars"][:, 0], s["stars"][:, 1]
        px = np.c_[np.ones(x.size), x, y, x**2, x * y, y**2]
        tx, ty = px @ s["cx"], px @ s["cy"]
        d = np.hypot(tx[:, None] - gx[None, :], ty[:, None] - gy[None, :])
        j = d.argmin(axis=1)
        ok = d[np.arange(x.size), j] < 0.6
        design = np.c_[tx[ok], ty[ok], np.ones(ok.sum())]
        keep = np.ones(ok.sum(), bool)
        for _ in range(3):
            mx = np.linalg.lstsq(design[keep], gx[j[ok]][keep], rcond=None)[0]
            my = np.linalg.lstsq(design[keep], gy[j[ok]][keep], rcond=None)[0]
            res = np.hypot(design @ mx - gx[j[ok]], design @ my - gy[j[ok]])
            keep = res < max(3 * np.median(res), 0.02)
        out[num] = (mx, my, int(keep.sum()), float(np.sqrt(np.mean(res[keep] ** 2))))
    return out


def measure(objects, setup, results, gaia):
    rows = []
    for num, s in setup.items():
        o = objects.loc[num]
        have = [r for r in results if num in r]
        aligned = {}
        for filt in ("F106", "F158"):
            stack = [subshift(np.nan_to_num(r[num]["cut"]), (-r[num]["shift"][1] - (r[num]["corner"][1] - s["center"][1]) * 0,
                     -r[num]["shift"][0]), order=3) for r in have if r["filt"] == filt]
            aligned[filt] = [(r[num]["corner"], im) for r, im in zip([r for r in have if r["filt"] == filt], stack)]

        def template(filt, corner):
            """Median des Ortsfesten im Himmelsausschnitt dieses Bildes."""
            pool = []
            for (cx, cy), im in aligned[filt]:
                canvas = np.full(im.shape, np.nan, np.float32)
                dx, dy = cx - corner[0], cy - corner[1]
                n = im.shape[0]
                if abs(dx) >= n or abs(dy) >= n:
                    continue
                canvas[max(0, dy) : min(n, n + dy), max(0, dx) : min(n, n + dx)] = im[max(0, -dy) : min(n, n - dy), max(0, -dx) : min(n, n - dx)]
                pool.append(canvas)
            return np.nanmedian(pool, axis=0)

        for r in have:
            c = r[num]
            filt = r["filt"]
            if filt == "F146":
                diff = np.nan_to_num(c["cut"]).astype(float)
            else:
                tmpl = subshift(np.nan_to_num(template(filt, c["corner"])), (c["shift"][1], c["shift"][0]), order=3)
                diff = np.nan_to_num(c["cut"] - tmpl)
                # Unter hellen Sternen bleiben Reste: solche Bilder auslassen.
                yy, xx = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1]
                under = tmpl[np.hypot(xx - c["pred"][0], yy - c["pred"][1]) <= 6]
                if np.max(under) > 3.0:
                    if o.speed_arcsec_per_hour < 4:  # langsam: eigener Beitrag zum Ortsfesten
                        continue
            trail = tuple(np.array(c["vpix"]) * EXPTIME / 3600)
            sub = diff[HALF - 12 : HALF + 13, HALF - 12 : HALF + 13]
            fx, fy, amp, snr, err, _ = gauss_fit(sub, c["pred"][0], c["pred"][1], c["sigma"], trail)
            if snr < 4 or np.hypot(fx - c["pred"][0], fy - c["pred"][1]) > 2.5:
                continue
            # Pixel im Referenzsystem, dann WCS und Gaia-Korrektur.
            x = c["corner"][0] + fx - c["shift"][0]
            y = c["corner"][1] + fy - c["shift"][1]
            px = np.array([1, x, y, x * x, x * y, y * y])
            t = np.array([px @ s["cx"], px @ s["cy"], 1.0])
            mx, my = gaia[num][:2]
            ra, dec = unplane(t @ mx, t @ my, o.ra_mid, o.dec_mid)
            rows.append({"object": num, "mjd": r["mjd"], "filter": filt, "ra": ra, "dec": dec,
                         "sigma_arcsec": float(np.hypot(*err) / np.sqrt(2) * 0.11), "snr": snr, "flux": amp,
                         "obs_x": r["obs"][0], "obs_y": r["obs"][1], "obs_z": r["obs"][2]})
    return pd.DataFrame(rows)


def sun(mjd):
    return get_body_barycentric("sun", Time(mjd, format="mjd", scale="utc")).xyz.to_value(u.km)


def fit_distance(p: pd.DataFrame, dist_au: np.ndarray, rdot: float = 0.0):
    """chi^2 als Funktion der Entfernung (vom Beobachter zur mittleren Zeit)."""
    t0 = p.mjd.median()
    ra0, dec0 = p.ra.median(), p.dec.median()
    dt = (p.mjd.to_numpy() - t0) * 86400
    obs = p[["obs_x", "obs_y", "obs_z"]].to_numpy()
    o0 = np.array([np.interp(t0, p.mjd, obs[:, k]) for k in range(3)])
    sun0 = sun(t0)
    mx, my = plane(p.ra.to_numpy(), p.dec.to_numpy(), ra0, dec0)
    sigma = np.hypot(p.sigma_arcsec.to_numpy(), 0.004)

    def vec(ra, dec):
        ra, dec = np.radians(ra), np.radians(dec)
        return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])

    def residuals(q, D):
        ra, dec = unplane(q[0], q[1], ra0, dec0)
        X0 = o0 + D * vec(ra, dec)
        rh = X0 - sun0
        r = np.linalg.norm(rh)
        rhat = rh / r
        e1 = np.cross([0, 0, 1], rhat)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(rhat, e1)
        V = q[2] * e1 + q[3] * e2 + rdot * rhat
        g = -GM_SUN * rh / r**3
        X = X0 + np.outer(dt, V) + 0.5 * np.outer(dt**2, g)
        d = X - obs
        d -= np.outer(np.linalg.norm(d, axis=1) / 299792.458, V)  # Lichtlaufzeit
        d /= np.linalg.norm(d, axis=1)[:, None]
        x, y = plane(np.degrees(np.arctan2(d[:, 1], d[:, 0])), np.degrees(np.arcsin(d[:, 2])), ra0, dec0)
        return np.r_[(x - mx) / sigma, (y - my) / sigma]

    chi, sols, keep = [], [], np.ones(2 * len(p), bool)
    # Ausreisser einmal bei guter Naeherung festlegen, dann fuer alle Entfernungen gleich.
    trial = [least_squares(residuals, [0, 0, 0, 0], args=(D * AU,), loss="cauchy", x_scale=[1, 1, 5, 5]) for D in dist_au[::4]]
    best = min(range(len(trial)), key=lambda i: trial[i].cost)
    r = np.abs(residuals(trial[best].x, dist_au[::4][best] * AU))
    keep = r < 4 * max(np.median(r) / 0.6745, 1)
    q = trial[best].x
    for D in dist_au:
        s = least_squares(lambda q_, D_: residuals(q_, D_)[keep], q, args=(D * AU,), x_scale=[1, 1, 5, 5])
        q = s.x
        chi.append(2 * s.cost)
        sols.append(s.x)
    chi = np.array(chi)
    scale = max(chi.min() / (keep.sum() - 5), 1.0)
    rms = np.sqrt(np.mean((residuals(sols[chi.argmin()], dist_au[chi.argmin()] * AU)[keep] * np.r_[sigma, sigma][keep]) ** 2))
    return (chi - chi.min()) / scale, float(rms), int((~keep).sum())


def jpl_distance(name: str, mjd: float, observer: np.ndarray) -> float:
    url = "https://ssd-api.jpl.nasa.gov/sbdb.api?" + urllib.parse.urlencode({"sstr": name})
    with urllib.request.urlopen(url, timeout=60) as response:
        orbit = json.load(response)["orbit"]
    el = {e["name"]: float(e["value"]) for e in orbit["elements"]}
    a, e = el["a"], el["e"]
    i, om, w = map(np.radians, (el["i"], el["om"], el["w"]))
    m = np.radians(el["ma"]) + np.sqrt(GM_SUN / (a * AU) ** 3) * (mjd + 2400000.5 - float(orbit["epoch"])) * 86400
    big_e = m
    for _ in range(30):
        big_e -= (big_e - e * np.sin(big_e) - m) / (1 - e * np.cos(big_e))
    xp, yp = a * (np.cos(big_e) - e), a * np.sqrt(1 - e * e) * np.sin(big_e)
    cw, sw, co, so, ci, si = np.cos(w), np.sin(w), np.cos(om), np.sin(om), np.cos(i), np.sin(i)
    ecl = np.array([(cw * co - sw * so * ci) * xp - (sw * co + cw * so * ci) * yp,
                    (cw * so + sw * co * ci) * xp + (cw * co * ci - sw * so) * yp,
                    sw * si * xp + cw * si * yp])
    eps = np.radians(23.439291)
    rot = np.array([[1, 0, 0], [0, np.cos(eps), -np.sin(eps)], [0, np.sin(eps), np.cos(eps)]])
    return float(np.linalg.norm(rot @ ecl * AU + sun(mjd) - observer) / AU)


def main() -> None:
    # Ausschnitte zwischenspeichern, damit Anpassungen ohne neue Downloads gehen.
    if CACHE.exists():
        with CACHE.open("rb") as fh:
            objects, setup, results = pickle.load(fh)
    else:
        objects, setup, results = collect()
        with CACHE.open("wb") as fh:
            pickle.dump((objects, setup, results), fh)
    gaia = gaia_correction(setup, objects)
    for num, (_, _, n, rms) in gaia.items():
        print(f"Gaia {DET} #{num}: {n} Sterne, rms {rms * 1000:.1f} mas")
    positions = measure(objects, setup, results, gaia)
    if positions.empty:
        sys.exit("Keine messbaren Positionen (Objekt am Detektorrand oder zu wenige Referenzsterne).")
    positions.to_csv(OUT_POS, index=False)
    names = targets()

    dist = np.geomspace(0.7, 300, 240)
    rows = []
    for num, p in positions.groupby("object"):
        chi, rms, rejected = fit_distance(p.reset_index(drop=True), dist)
        ok = dist[chi < 4]
        mid = p.mjd.median()
        row = {"object": num, "name": names[num], "n": len(p), "span_h": (p.mjd.max() - p.mjd.min()) * 24,
               "rms_mas": rms * 1000, "rejected": rejected, "dist_au": dist[chi.argmin()],
               "lo_2sigma": ok.min(), "hi_2sigma": ok.max(), "jpl_au": np.nan}
        if names[num]:
            obs = p.iloc[(p.mjd - mid).abs().argmin()][["obs_x", "obs_y", "obs_z"]].to_numpy(float)
            row["jpl_au"] = jpl_distance(names[num], mid, obs)
        else:
            row["dchi2_8au"] = float(np.interp(8.0, dist, chi))
            # Robustheit: radiale Geschwindigkeit und Weglassen einzelner Zeitbloecke.
            fine = np.geomspace(row["dist_au"] / 2, row["dist_au"] * 2, 120)
            p = p.reset_index(drop=True)
            for v in (-4, 4):
                row[f"dist_rdot{v:+d}kms"] = fine[fit_distance(p, fine, v)[0].argmin()]
            blocks = np.array_split(p.sort_values("mjd").index, 8)
            jack = np.array([1 / fine[fit_distance(p.drop(b).reset_index(drop=True), fine)[0].argmin()] for b in blocks])
            sig = np.sqrt(7 / 8 * np.sum((jack - jack.mean()) ** 2))
            row["jackknife_lo"] = 1 / (1 / row["dist_au"] + 2 * sig)
            row["jackknife_hi"] = 1 / max(1 / row["dist_au"] - 2 * sig, 1 / 1000)
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(OUT_DIST, index=False)
    print(table.round(3).T.to_string())


if __name__ == "__main__":
    main()
