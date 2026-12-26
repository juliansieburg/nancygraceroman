#!/usr/bin/env python3
"""Haertetest fuer die Objekte aus 13_verify_p1083.py.

Die Bahn jedes Objekts wird vorhergesagt (auch ausserhalb des Zeitraums, in
dem es verknuepft wurde) und in F106 und F158 getrennt nachgemessen: mittleres
mitbewegtes Bild, Messfenster mit der aus der Geschwindigkeit folgenden
Strichlaenge und -richtung, Rauschen aus gleichen Fenstern daneben.
"""
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DET = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
WORK = ROOT / "downloads" / "p1083"
OBJECTS = ROOT / "data" / f"roman_p1083_crossmatch_{DET}.csv"
OUT = ROOT / "data" / f"roman_p1083_forced_{DET}.csv"
HALF, PER_FILTER, EXPTIME_H = 40, 16, 294.11 / 3600


def fetch(obs_id: str) -> Path | None:
    path = WORK / f"{obs_id}_cal.asdf"
    if path.exists():
        return path
    for _ in range(3):
        try:
            status, _, _ = MastMissions(mission="roman").download_file(path.name, local_path=str(path))
            if status == "COMPLETE":
                return path
        except Exception as exc:  # noqa: BLE001
            print(f"{obs_id}: {exc}", flush=True)
        time.sleep(5)
    return None


def aperture_snr(image: np.ndarray, direction: np.ndarray, length: float) -> float:
    yy, xx = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1]

    def flux(dx, dy):
        along = (xx - dx) * direction[0] + (yy - dy) * direction[1]
        across = -(xx - dx) * direction[1] + (yy - dy) * direction[0]
        inside = (np.abs(along) <= length / 2 + 2) & (np.abs(across) <= 2.5)
        return np.nanmean(image[inside])

    off = [flux(dx, dy) for dx in range(-30, 31, 10) for dy in range(-30, 31, 10) if np.hypot(dx, dy) >= 20]
    med = np.nanmedian(off)
    noise = 1.4826 * np.nanmedian(np.abs(np.array(off) - med))
    return (flux(0, 0) - med) / noise


def main() -> None:
    objects = pd.read_csv(OBJECTS)
    cosd = np.cos(np.radians(objects.dec_mid.median()))
    ra0, dec0 = objects.ra_mid.median(), objects.dec_mid.median()
    frames = []
    for path in WORK.glob(f"*_{DET}_*.csv"):
        head = pd.read_csv(path, usecols=["mjd", "filter"], nrows=1)
        frames.append((head.mjd[0], head["filter"][0], path.stem))
    frames = pd.DataFrame(frames, columns=["mjd", "filter", "obs_id"]).sort_values("mjd")
    pick = []
    for filt in ("F106", "F158"):
        s = frames[frames["filter"] == filt]
        pick.append(s.iloc[np.unique(np.linspace(0, len(s) - 1, PER_FILTER).astype(int))])
    pick = pd.concat(pick)

    cuts = {(o, f): [] for o in objects.object for f in ("F106", "F158")}
    geometry = {}
    for row in pick.itertuples():
        path = fetch(row.obs_id)
        if path is None:
            print(f"uebersprungen: {row.obs_id}", flush=True)
            continue
        try:
            dm = open_roman_asdf(path)
            data = np.array(dm.data, dtype=np.float32)
        finally:
            if not os.environ.get("KEEP_FRAMES"):
                os.remove(path)
        data -= np.nanmedian(data)
        cat = pd.read_csv(WORK / f"{row.obs_id}.csv")
        u, v = (cat.ra - ra0) * cosd * 3600, (cat.dec - dec0) * 3600
        design = np.c_[u, v, np.ones(len(cat)), u**2, u * v, v**2]
        ax = np.linalg.lstsq(design, cat.x, rcond=None)[0]
        ay = np.linalg.lstsq(design, cat.y, rcond=None)[0]
        for o in objects.itertuples():
            vu = o.speed_arcsec_per_hour * np.sin(np.radians(o.pa_deg))
            vv = o.speed_arcsec_per_hour * np.cos(np.radians(o.pa_deg))
            h = (row.mjd - o.mjd_mid) * 24
            pu = (o.ra_mid - ra0) * cosd * 3600 + vu * h
            pv = (o.dec_mid - dec0) * 3600 + vv * h
            d = np.array([pu, pv, 1, pu * pu, pu * pv, pv * pv])
            x, y = int(round(d @ ax)), int(round(d @ ay))
            if HALF <= x < 4088 - HALF and HALF <= y < 4088 - HALF:
                cuts[(o.object, row.filter)].append(data[y - HALF : y + HALF + 1, x - HALF : x + HALF + 1].copy())
            vec = np.array([ax[0] * vu + ax[1] * vv, ay[0] * vu + ay[1] * vv])  # Pixel je Stunde
            geometry[o.object] = (vec / np.linalg.norm(vec), np.linalg.norm(vec) * EXPTIME_H)

    rows = []
    for o in objects.itertuples():
        out = {"object": o.object}
        for filt in ("F106", "F158"):
            stack = cuts[(o.object, filt)]
            out[f"n_{filt}"] = len(stack)
            # Nur Mittelung mit Ausreisserschutz; Rauschen wird empirisch bestimmt.
            out[f"snr_{filt}"] = aperture_snr(np.nanmedian(stack, axis=0), *geometry[o.object]) if len(stack) >= 5 else np.nan
        out["trail_px"] = geometry[o.object][1]
        rows.append(out)
    table = objects.merge(pd.DataFrame(rows), on="object")
    table.to_csv(OUT, index=False)
    print(table[["object", "known_name", "n", "filters", "speed_arcsec_per_hour", "pa_deg", "trail_px", "n_F106", "snr_F106", "n_F158", "snr_F158"]].round(2).to_string(index=False))

    print("\nMoegliche Doppelungen (gleiche Geschwindigkeit, nahe Bahn):")
    vel = np.c_[objects.speed_arcsec_per_hour * np.sin(np.radians(objects.pa_deg)), objects.speed_arcsec_per_hour * np.cos(np.radians(objects.pa_deg))]
    pos = np.c_[(objects.ra_mid - ra0) * cosd * 3600, (objects.dec_mid - dec0) * 3600]
    for i in range(len(objects)):
        for j in range(i + 1, len(objects)):
            dv = np.linalg.norm(vel[i] - vel[j])
            h = (objects.mjd_mid[j] - objects.mjd_mid[i]) * 24
            sep = np.linalg.norm(pos[i] + vel[i] * h - pos[j])
            if dv < 0.6 and sep < 4:
                print(f"  {objects.object[i]} ~ {objects.object[j]}: Abstand {sep:.2f}\", dv {dv:.2f}\"/h")


if __name__ == "__main__":
    main()
