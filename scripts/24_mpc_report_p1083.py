#!/usr/bin/env python3
"""Meldedateien im ADES-PSV-Format fuer das Minor Planet Center erzeugen.
Es wird nichts verschickt.

Je Objekt bis zu 8 Einzelbilder (F106/F158), ueber die Nacht verteilt, jeweils
das mit dem besten Signal im Zeitabschnitt, und nur ab Signal/Rauschen 5 im
Einzelbild (Aperturmessung). Objekte mit weniger als 3 solchen Bildern fehlen. Zeit und Flusskalibration kommen
aus dem Kopf jedes Bildes, die Helligkeit wird je Bild einzeln gemessen.

Braucht die Zwischenspeicher aus 18_distance_p1083.py. Die Namen in der
Kopfzeile sind Platzhalter und muessen vor dem Einreichen ersetzt werden."""
import importlib.util
import os
import pickle
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
warnings.filterwarnings("ignore")

import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.coordinates import get_body_barycentric  # noqa: E402
from astropy.time import Time  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402
from scipy.ndimage import shift  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

# Strichmodell-Anpassung aus Skript 18 (fuer die Mitte der Messblende).
_spec = importlib.util.spec_from_file_location("dist", Path(__file__).with_name("18_distance_p1083.py"))
_dist = importlib.util.module_from_spec(_spec)
_argv, sys.argv = sys.argv, sys.argv[:1]
_spec.loader.exec_module(_dist)
sys.argv = _argv

ROOT = Path(__file__).resolve().parents[1]
DATA, WORK = ROOT / "data", ROOT / "downloads" / "p1083"
OUT = DATA / "mpc"
NAME = "X. NACHNAME"  # Platzhalter: eigene Initialen und Nachname
N_PER_OBJECT = 8
RADIUS = 2  # Pixel Aperturradius fuer Auswahl und Signal/Rauschen
MAG_RADIUS = 4  # groessere Blende fuer die Helligkeit (unempfindlicher gegen Zentrierfehler)
MIN_SNR = 5.0
START = [("wfi08", 0), ("wfi14", 1), ("wfi07", 0)]  # die sichersten, fuer die erste Meldung

COLUMNS = ["trkSub", "mode", "stn", "sys", "ctr", "pos1", "pos2", "pos3", "obsTime", "ra", "dec",
           "rmsRA", "rmsDec", "astCat", "mag", "rmsMag", "band", "photAp", "logSNR", "exp", "remarks"]


def load_cache(det: str, num: int):
    for path in sorted(WORK.glob(f"astrometry_cache_{det}_*.pkl")):
        _, _, results = pickle.load(path.open("rb"))
        if any(num in r for r in results):
            return results
    raise FileNotFoundError(f"kein Zwischenspeicher fuer {det}/{num}")


def on_sky(r, num, corner):
    c = r[num]
    im = shift(np.nan_to_num(c["cut"]), (-c["shift"][1], -c["shift"][0]), order=3)
    out, n = np.full(im.shape, np.nan, np.float32), im.shape[0]
    dx, dy = c["corner"][0] - corner[0], c["corner"][1] - corner[1]
    out[max(0, dy) : min(n, n + dy), max(0, dx) : min(n, n + dx)] = im[max(0, -dy) : min(n, n - dy), max(0, -dx) : min(n, n - dx)]
    return out


def difference(results, num, r):
    """Ausschnitt ohne Ortsfestes und das abgezogene Ortsfeste selbst."""
    c = r[num]
    pool = [on_sky(o, num, c["corner"]) for o in results if o["filt"] == r["filt"] and num in o]
    template = shift(np.nan_to_num(np.nanmedian(pool, axis=0)), (c["shift"][1], c["shift"][0]), order=3)
    return np.nan_to_num(c["cut"] - template), template


def aperture(img, x, y, radius, inner, outer):
    """Fluss, Rauschen der Summe."""
    h = img.shape[0] // 2
    yy, xx = np.mgrid[-h : h + 1, -h : h + 1]
    d = np.hypot(xx - x, yy - y)
    ring = img[(d > inner) & (d < outer)]
    bg = np.nanmedian(ring)
    noise = 1.4826 * np.nanmedian(np.abs(ring - bg))
    core = img[d <= radius] - bg
    return float(np.nansum(core)), float(noise * np.sqrt(core.size))


def select(det: str, num: int, results) -> pd.DataFrame:
    p = pd.read_csv(DATA / f"roman_p1083_astrometry_{det}.csv").query("object == @num").sort_values("mjd")
    h = (p.mjd - p.mjd.mean()) * 24
    cosd = np.cos(np.radians(p.dec.mean()))
    x, y = (p.ra - p.ra.mean()) * cosd * 3600, (p.dec - p.dec.mean()) * 3600
    res = np.hypot(x - np.polyval(np.polyfit(h, x, 2), h), y - np.polyval(np.polyfit(h, y, 2), h))
    p = p[(p.snr >= 5) & (res < 2.5 * res.median()) & p["filter"].isin(["F106", "F158"])].copy()
    by_mjd = {round(r["mjd"], 6): r for r in results}
    measured = []
    for row in p.itertuples():
        r = by_mjd[round(row.mjd, 6)]
        diff, template = difference(results, num, r)
        c = r[num]
        px, py = c["pred"]
        trail = tuple(np.array(c["vpix"]) * _dist.EXPTIME / 3600)
        fx, fy = _dist.gauss_fit(diff[28:53, 28:53], px, py, c["sigma"], trail)[:2]
        if np.hypot(fx - px, fy - py) > 2.5:
            fx, fy = px, py
        flux, noise = aperture(diff, fx, fy, RADIUS, 8, 14)
        under = aperture(template, fx, fy, RADIUS, 8, 14)[0]
        on_star = not under < 0.5 * flux
        measured.append((np.nan if on_star else flux / noise, fx, fy))
    p["phot_snr"], p["fx"], p["fy"] = np.array(measured).T
    p = p[p.phot_snr >= MIN_SNR]
    if len(p) < 3:
        return p.assign(det=det, num=num)
    bins = np.minimum(((p.mjd - p.mjd.min()) / (np.ptp(p.mjd) + 1e-9) * N_PER_OBJECT).astype(int), N_PER_OBJECT - 1)
    return p.loc[p.groupby(bins).phot_snr.idxmax()].assign(det=det, num=num)


def frame_info(det: str, obs_id: str) -> dict:
    """Mittlere Belichtungszeit, Kalibration, Aperturkorrektur und Roman-Position."""
    path = WORK / f"mpc_{obs_id}_cal.asdf"
    for _ in range(3):
        try:
            status, _, _ = MastMissions(mission="roman").download_file(f"{obs_id}_cal.asdf", local_path=str(path))
            if status == "COMPLETE":
                break
        except Exception as exc:  # noqa: BLE001
            print(exc, flush=True)
        time.sleep(5)
    try:
        dm = open_roman_asdf(path)
        start, end = Time(dm.meta.exposure.start_time), Time(dm.meta.exposure.end_time)
        mid = (start + (end - start) / 2).utc
        ph, eph = dm.meta.photometry, dm.meta.ephemeris
        data = np.array(dm.data, np.float32)
        data -= np.nanmedian(data)
        cat = pd.read_csv(WORK / f"{obs_id}.csv")
        stars = cat[(cat.elongation < 1.15) & (cat.peak < cat.peak.quantile(0.99)) & cat.x.between(60, 4020)
                    & cat.y.between(60, 4020)].nlargest(150, "flux")
        ratios = []
        for sx, sy in stars[["x", "y"]].to_numpy():
            i, j = int(round(sx)), int(round(sy))
            cut = data[j - 30 : j + 31, i - 30 : i + 31]
            small = aperture(cut, sx - i, sy - j, MAG_RADIUS, 18, 28)[0]
            big = aperture(cut, sx - i, sy - j, 15, 18, 28)[0]
            if small > 0 and 1 < big / small < 3:
                ratios.append(big / small)
        pos = np.array([eph["spatial_x"], eph["spatial_y"], eph["spatial_z"]], float)
        vel = np.array([eph["velocity_x"], eph["velocity_y"], eph["velocity_z"]], float)
        pos = pos + vel * (mid.mjd - float(eph["time"])) * 86400
        return {"mid": mid, "exp": float((end - start).to_value(u.s)),
                "zero": float(ph["conversion_megajanskys"]) * float(ph["pixel_area"]) * 1e6,
                "apcor": float(np.median(ratios)),
                "geo": pos - get_body_barycentric("earth", mid).xyz.to_value(u.km)}
    finally:
        os.remove(path)


def header(comment: str) -> str:
    lines = ["# version=2022", "# observatory", "! mpcCode 289", "! name Nancy Grace Roman Space Telescope",
             "# submitter", f"! name {NAME}", "# measurers", f"! name {NAME}",
             "# telescope", "! design Reflector", "! aperture 2.4", "! detector CMO", "! name Roman WFI",
             "# comment", "! line Archival data: public Roman WFI program 1083 (MAST).",
             "! line Single frames, static sky subtracted; astrometry tied to Gaia DR3.",
             "! line Magnitudes are AB in the Roman filter given in remarks.",
             "! line Analysis software written with AI assistance.", f"! line {comment}"]
    return "\n".join(lines) + "\n"


def main() -> None:
    table = pd.read_csv(DATA / "roman_p1083_distant_objects.csv")
    good = table[(table.hi < 900) & (table.hi / table.lo <= 2)].sort_values("ab_f158")
    caches, chosen = {}, []
    for o in good.itertuples():
        caches[o.detektor, o.object] = load_cache(o.detektor, o.object)
        part = select(o.detektor, o.object, caches[o.detektor, o.object])
        if len(part) < 3:
            print(f"{o.detektor}/{o.object}: nur {len(part)} Einzelbilder mit Signal/Rauschen >= {MIN_SNR:g}, nicht gemeldet")
        else:
            chosen.append(part)
    chosen = pd.concat(chosen)

    names = {}
    for det in chosen.det.unique():
        for path in WORK.glob(f"r0108301*_{det}_*.csv"):
            names[det, round(pd.read_csv(path, usecols=["mjd"], nrows=1).mjd.iloc[0], 6)] = path.stem
    chosen["obs_id"] = [names[r.det, round(r.mjd, 6)] for r in chosen.itertuples()]
    stash = WORK / f"mpc_frames_r{MAG_RADIUS}.pkl"
    info = pickle.load(stash.open("rb")) if stash.exists() else {}
    for det, obs_id in chosen[["det", "obs_id"]].drop_duplicates().itertuples(index=False):
        if obs_id not in info:
            info[obs_id] = frame_info(det, obs_id)
            stash.write_bytes(pickle.dumps(info))

    rows, offsets = [], []
    for row in chosen.itertuples():
        results = caches[row.det, row.num]
        r = next(r for r in results if round(r["mjd"], 6) == round(row.mjd, 6))
        f = info[row.obs_id]
        offsets.append((f["mid"].mjd - row.mjd) * 86400)
        diff, _ = difference(results, row.num, r)
        flux, noise = aperture(diff, row.fx, row.fy, RADIUS, 8, 14)
        snr = flux / noise
        flux_mag, noise_mag = aperture(diff, row.fx, row.fy, MAG_RADIUS, 8, 14)
        mag = -2.5 * np.log10(flux_mag * f["apcor"] * f["zero"] / 3631)
        # Bildfehler und Gaia-Bindung, mindestens die Streuung um die angepasste Bahn.
        fit = pd.read_csv(DATA / f"roman_p1083_distance_fit_{row.det}.csv").set_index("object").rms_mas[row.num]
        rms = float(max(np.hypot(row.sigma_arcsec, 0.015), fit / 1000))
        # Helligkeit nur angeben, wenn sie in der groesseren Blende messbar ist.
        phot = {"mag": "", "rmsMag": "", "band": "", "photAp": ""}
        if flux_mag > 2 * noise_mag:
            phot = {"mag": f"{mag:.2f}", "rmsMag": f"{np.hypot(1.0857 * noise_mag / flux_mag, 0.07):.2f}",
                    "band": "IR", "photAp": f"{MAG_RADIUS * 0.11:.2f}"}
        geo = f["geo"]
        rows.append({
            "det": row.det, "num": row.num,
            "trkSub": f"R{int(row.det[3:]):02d}{row.num:03d}", "mode": "CMO", "stn": "289", "sys": "ICRF_KM",
            "ctr": "399", "pos1": f"{geo[0]:.0f}", "pos2": f"{geo[1]:.0f}", "pos3": f"{geo[2]:.0f}",
            "obsTime": f["mid"].strftime("%Y-%m-%dT%H:%M:") + f"{float(f['mid'].strftime('%S.%f')):05.2f}Z",
            "ra": f"{row.ra:.7f}", "dec": f"{row.dec:.7f}", "rmsRA": f"{rms:.3f}", "rmsDec": f"{rms:.3f}",
            "astCat": "Gaia3", **phot, "logSNR": f"{np.log10(snr):.2f}",
            "exp": f"{f['exp']:.1f}", "remarks": f"{row.filter} AB", "snr": snr,
        })
    out = pd.DataFrame(rows)
    print(f"Kopfzeit minus verwendete Zeit: {min(offsets):+.2f} bis {max(offsets):+.2f} s")
    print(out.groupby("trkSub").agg(n=("snr", "size"), snr_min=("snr", "min"), snr_median=("snr", "median")).round(1))

    OUT.mkdir(exist_ok=True)
    start = out[[(d, n) in START for d, n in zip(out.det, out.num)]]
    for name, part, comment in (
        ("roman_p1083_mpc_alle.psv", out, "Candidate distant objects, one night (2026-09-30/10-01)."),
        ("roman_p1083_mpc_start3.psv", start, "Three best candidate distant objects, one night (2026-09-30/10-01)."),
    ):
        body = "|".join(COLUMNS) + "\n" + "".join("|".join(str(v) for v in r) + "\n" for r in part[COLUMNS].to_numpy())
        (OUT / name).write_text(header(comment) + body, encoding="ascii")
        print(name, part.trkSub.nunique(), "Objekte,", len(part), "Messungen")


if __name__ == "__main__":
    main()
