#!/usr/bin/env python3
"""Kennwerte und Kurven der 18 Quellen aus CAR-912, die in den abgefragten
Katalogen fehlen: Periode, Epoche (HJD), Helligkeit, Phasenbild.

Voraussetzung: 25_extract_car912.py, 27_candidates_car912.py.
Ergebnis: data/vsx/quellen.csv und data/vsx/plots/nrNN.png

Helligkeiten sind genaeherte AB-Groessen im Filter F146 (Kalibrierung aus dem
Dateikopf, Blendenkorrektur aus freistehenden Sternen, etwa +-0,1 mag).
"""
import importlib.util
import re
from pathlib import Path

import astropy.units as u
import matplotlib
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("search", Path(__file__).with_name("26_search_car912.py"))
search = importlib.util.module_from_spec(spec)
spec.loader.exec_module(search)
spec = importlib.util.spec_from_file_location("ex", Path(__file__).with_name("25_extract_car912.py"))
ex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ex)

APERTURE = 1.28  # Fluss innerhalb 15 px / innerhalb 3 px, freistehende Sterne
M13 = SkyCoord(250.4235 * u.deg, 36.4613 * u.deg)
# Nummer, Zeile in roman_car912_candidates.csv, Art, VSX-Typ, Periodenstart (h), Oberwellen
SOURCES = [
    (1, 2, "periodisch", "EW", 5.58, 8), (2, 28, "periodisch", "EA", 3.32, 24),
    (3, 33, "periodisch", "EB", 9.45, 12), (4, 30, "periodisch", "EA", 10.0, 20),
    (5, 0, "senke", "EA", None, 0), (6, 1, "senke", "EA", None, 0), (7, 44, "senke", "E", None, 0),
    (8, 24, "senke", "EA", None, 0), (9, 12, "senke", "EA", None, 0), (10, 22, "senke", "EA", None, 0),
    (11, 21, "senke", "EA", None, 0), (12, 4, "senke", "EA", None, 0), (13, 25, "senke", "EA", None, 0),
    (14, 49, "senke", "E", None, 0), (15, 9, "puls", "DSCT|SXPHE", 1.081, 3),
    (16, 26, "puls", "SXPHE:", 0.962, 2), (17, 41, "flare", "UV", None, 0), (18, 38, "senke", "E:", None, 0),
]
# Dieselbe Quelle im anderen Block (Nummer: Block, Detektor, Stern): Periode aus beiden, 33 Tage Abstand
PARTNER = {1: (1, "wfi02", 4786), 3: (2, "wfi14", 5751), 4: (1, "wfi10", 605)}


def design(t, period, harmonics):
    phase = 2 * np.pi * np.outer(t / period, np.arange(1, harmonics + 1))
    return np.c_[np.ones(len(t)), np.sin(phase), np.cos(phase)]


def fit_period(t, v, start, harmonics):
    """Periode (h) aus einer Fourier-Reihe; Fehler aus dem Anstieg von chi^2 (verdoppelt)."""
    grid = start * np.linspace(0.96, 1.04, 1601)
    chi = []
    for p in grid:
        x = design(t, p, harmonics)
        chi.append(((v - x @ np.linalg.lstsq(x, v, rcond=None)[0]) ** 2).sum())
    chi = np.array(chi)
    best = int(chi.argmin())
    x = design(t, grid[best], harmonics)
    coef = np.linalg.lstsq(x, v, rcond=None)[0]
    ok = grid[chi <= chi[best] * (1 + 1 / (len(t) - x.shape[1]))]
    return grid[best], max(np.ptp(ok), grid[1] - grid[0]), coef


def fit_both(curves, period, harmonics):
    """Genauere Periode (Tage) aus zwei Bloecken; liefert auch den Abstand zur naechstbesten Loesung."""
    time = np.concatenate([c[0] for c in curves])
    v = np.concatenate([c[1] for c in curves])
    block = np.concatenate([np.full(len(c[0]), i) for i, c in enumerate(curves)])
    t = time - time.min()
    grid = np.arange(period * 0.975, period * 1.025, 0.000004)
    chi = []
    for p in grid:
        x = np.c_[block == 0, block == 1, design(t, p, harmonics)[:, 1:]].astype(float)
        chi.append(((v - x @ np.linalg.lstsq(x, v, rcond=None)[0]) ** 2).sum())
    chi = np.array(chi)
    scaled = (chi - chi.min()) / (chi.min() / (len(t) - 2 * harmonics - 2))
    best = grid[chi.argmin()]
    error = max(np.ptp(grid[scaled < 9]) / 2, 0.000004)
    alias = scaled[np.abs(grid - best) > 0.002].min()
    return best, error, alias


def light_curve(cache, block, det, star):
    if (block, det) not in cache:
        data = np.load(search.WORK / f"b{block}_{det}.npz")
        rel, median = search.relative_flux(data)
        cache[block, det] = (search.clean(rel, search.noise(rel, median)[0]), data["mjd"], median,
                             zeropoint(block, det, data["obs_id"][0]))
    rel, mjd, median, jy = cache[block, det]
    ok = np.isfinite(rel[:, star])
    return mjd[ok], rel[ok, star], mjd[0], median[star] * jy


def mid_eclipse(t, v, depth):
    """Mitte einer Senke: Zeitpunkt, um den die Kurve am besten gespiegelt passt."""
    smooth = pd.Series(v).rolling(9, center=True, min_periods=1).median().to_numpy()
    low = t[smooth < 1 - 0.5 * depth]
    near = np.median(low)
    half = max((low.max() - low.min()) * 0.9, 0.3)
    best = None
    for t0 in np.arange(near - 0.4, near + 0.4, 0.002):
        m = np.abs(t - t0) < half
        mirror = 2 * t0 - t[m]
        inside = (mirror >= t[0]) & (mirror <= t[-1])
        if inside.sum() < 10:
            continue
        score = np.mean((v[m][inside] - np.interp(mirror[inside], t, v)) ** 2)
        if best is None or score < best[0]:
            best = (score, t0)
    return best[1]


def zeropoint(block, det, obs_id):
    """Fluss in Jansky je Messeinheit aus dem Kopf einer Datei."""
    head = ex.get(f"{ex.BASE}{obs_id}_cal.asdf", "0-400000").decode("latin1")
    conv = float(re.search(r"conversion_megajanskys: ([\d.eE+-]+)", head).group(1))
    area = float(re.search(r"pixel_area: ([\d.eE+-]+)", head).group(1))
    return conv * area * 1e6


def main() -> None:
    cand = pd.read_csv(ROOT / "data" / "roman_car912_candidates.csv")
    out = ROOT / "data" / "vsx"
    (out / "plots").mkdir(parents=True, exist_ok=True)
    rows, cache = [], {}
    for number, row, kind, vsx_type, start, harmonics in SOURCES:
        q = cand.loc[row]
        key = (int(q.block), q.det)
        star = int(q.star)
        when, v, start_mjd, flux_jy = light_curve(cache, *key, star)
        t = (when - start_mjd) * 24
        base = 8.90 - 2.5 * np.log10(flux_jy * APERTURE)
        period = error = duration = alias = np.nan
        if kind in ("periodisch", "puls"):
            period, error, coef = fit_period(t, v, start, harmonics)
            if number in PARTNER:
                other = light_curve(cache, *PARTNER[number])
                days, err_days, alias = fit_both([(when, v), other[:2]], period / 24, harmonics)
                period, error = days * 24, err_days * 24
                x = design(t, period, harmonics)
                coef = np.linalg.lstsq(x, v, rcond=None)[0]
            grid = np.linspace(0, period, 4000, endpoint=False)
            model = design(grid, period, harmonics) @ coef
            t0 = grid[model.argmax() if kind == "puls" else model.argmin()]
            t0 += period * np.ceil((t[0] - t0) / period)
            bright, faint = model.max(), model.min()
        elif kind == "flare":
            t0 = t[v.argmax()]
            bright, faint = v.max(), 1.0
        else:
            smooth = pd.Series(v).rolling(5, center=True, min_periods=3).median().to_numpy()
            depth = 1 - np.nanpercentile(smooth, 0.5)
            t0 = mid_eclipse(t, v, depth)
            bright, faint = 1.0, np.nanmedian(v[np.abs(t - t0) < 0.12])
            below = np.flatnonzero(smooth < 1 - 0.1 * depth)
            centre = int(np.abs(t - t0).argmin())
            groups = np.split(below, np.flatnonzero(np.diff(below) > 3) + 1)
            group = min(groups, key=lambda g: np.abs(g - centre).min())
            duration = t[group[-1]] - t[group[0]]
        sky = SkyCoord(q.ra * u.deg, q.dec * u.deg)
        epoch = Time(start_mjd + t0 / 24, format="mjd", scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, u.m))
        hjd = (epoch + epoch.light_travel_time(sky, "heliocentric")).jd
        ra_h = sky.ra.to_string(unit=u.hourangle, sep=" ", precision=2, pad=True)
        dec_d = sky.dec.to_string(sep=" ", precision=1, alwayssign=True, pad=True)
        rows.append({"nr": number, "block": key[0], "det": key[1], "stern": star, "ra_deg": q.ra, "dec_deg": q.dec,
                     "ra_j2000": ra_h, "dec_j2000": dec_d, "typ": vsx_type, "periode_d": period / 24,
                     "periode_fehler_d": error / 24, "abstand_alias_chi2": alias, "epoche_hjd": hjd, "hell_mag": base - 2.5 * np.log10(bright),
                     "schwach_mag": base - 2.5 * np.log10(faint), "dauer_h": duration,
                     "abstand_m13_arcmin": M13.separation(sky).arcmin, "datum": epoch.strftime("%Y-%m-%d")})

        fig, ax = plt.subplots(figsize=(8, 4.2))
        mags = base - 2.5 * np.log10(v)
        if kind in ("periodisch", "puls"):
            phase = ((t - t0) / period) % 1
            for offset in (-1, 0, 1):
                ax.plot(phase + offset, mags, "k.", ms=3)
            ax.set_xlim(-0.25, 1.75)
            ax.set_xlabel(f"Phase  (P = {period / 24:.5f} d, epoch HJD {hjd:.4f})")
        else:
            ax.plot(when - 61300, mags, "k.", ms=3)
            ax.set_xlabel(f"MJD - 61300 (UTC)   mid-event HJD {hjd:.4f}")
        ax.invert_yaxis()
        ax.set_ylabel("approx. AB mag, Roman WFI F146")
        ax.set_title(f"Roman program 1055  {ra_h} {dec_d} (J2000)  {vsx_type}", fontsize=10)
        plt.tight_layout()
        plt.savefig(out / "plots" / f"nr{number:02d}.png", dpi=120)
        plt.close()
    table = pd.DataFrame(rows)
    table.to_csv(out / "quellen.csv", index=False, float_format="%.7f")
    print(table[["nr", "typ", "periode_d", "periode_fehler_d", "epoche_hjd", "hell_mag", "schwach_mag", "dauer_h",
                 "abstand_m13_arcmin", "datum"]].to_string(index=False))


if __name__ == "__main__":
    main()
