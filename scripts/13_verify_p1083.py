#!/usr/bin/env python3
"""Spuren aus 12_link_p1083.py pruefen: Doppelungen zusammenfuehren, dann in
den Originalbildern entlang der Bahn stapeln (ein echtes Objekt erscheint im
mitbewegten Stapel als Quelle, ein Zufallsprodukt nicht)."""
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DET = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
WORK = ROOT / "downloads" / "p1083"
TRACKS = ROOT / "data" / f"roman_p1083_tracks_{DET}.csv"
POINTS = ROOT / "data" / f"roman_p1083_track_points_{DET}.csv"
OBJECTS = ROOT / "data" / f"roman_p1083_objects_{DET}.csv"
PNG = ROOT / "data" / f"roman_p1083_stacks_{DET}.png"
HALF = 20  # Pixel
N_STACK = 14


def merge(points: pd.DataFrame) -> pd.DataFrame:
    """Teilspuren desselben Objekts anhand einer gemeinsamen Geradenanpassung vereinen."""
    ra0, dec0 = points.ra.mean(), points.dec.mean()
    points = points.assign(
        x=(points.ra - ra0) * np.cos(np.radians(dec0)) * 3600,
        y=(points.dec - dec0) * 3600,
        h=(points.mjd - points.mjd.min()) * 24,
    )
    groups = [g for _, g in sorted(points.groupby("track"), key=lambda kv: -len(kv[1]))]
    merged = []
    for g in groups:
        for i, m in enumerate(merged):
            both = pd.concat([m, g]).drop_duplicates(["mjd", "x", "y"])
            rx = both.x - np.polyval(np.polyfit(both.h, both.x, 1), both.h)
            ry = both.y - np.polyval(np.polyfit(both.h, both.y, 1), both.h)
            if np.sqrt(np.mean(rx**2 + ry**2)) < 0.25:
                merged[i] = both
                break
        else:
            merged.append(g)
    return pd.concat([m.assign(object=i) for i, m in enumerate(merged)]), ra0, dec0


def main() -> None:
    points, ra0, dec0 = merge(pd.read_csv(POINTS))
    rows, fits = [], []
    for obj, p in points.groupby("object"):
        px, py = np.polyfit(p.h, p.x, 1), np.polyfit(p.h, p.y, 1)
        rms = np.sqrt(np.mean((p.x - np.polyval(px, p.h)) ** 2 + (p.y - np.polyval(py, p.h)) ** 2))
        mid = p.h.median()
        fits.append((px, py))
        rows.append(
            {
                "object": obj,
                "n": len(p),
                "hours": np.ptp(p.h),
                "filters": "+".join(sorted(p["filter"].unique())),
                "speed_arcsec_per_hour": np.hypot(px[0], py[0]),
                "pa_deg": np.degrees(np.arctan2(px[0], py[0])) % 360,
                "rms_arcsec": rms,
                "mjd_mid": points.mjd.min() + mid / 24,
                "ra_mid": ra0 + np.polyval(px, mid) / 3600 / np.cos(np.radians(dec0)),
                "dec_mid": dec0 + np.polyval(py, mid) / 3600,
                "flux_median": p.flux.median(),
            }
        )
    table = pd.DataFrame(rows)

    t0 = points.mjd.min()
    frames = []
    for path in sorted(WORK.glob(f"*_{DET}_*.csv")):
        frames.append((pd.read_csv(path, usecols=["mjd"], nrows=1).mjd.iloc[0], path.stem))
    frames.sort()

    moving = [[] for _ in rows]
    fixed = [[] for _ in rows]
    # Je Objekt N_STACK Bilder aus dem Zeitraum, in dem es nachgewiesen wurde.
    wanted: dict[str, list[tuple[int, float]]] = {}
    for obj, p in points.groupby("object"):
        inside = [f for f in frames if p.mjd.min() - 1e-4 <= f[0] <= p.mjd.max() + 1e-4]
        for k in np.unique(np.linspace(0, len(inside) - 1, N_STACK).astype(int)):
            wanted.setdefault(inside[k][1], []).append((obj, inside[k][0]))

    print(f"{len(table)} Objekte, lade {len(wanted)} Bilder erneut", flush=True)
    for obs_id, items in wanted.items():
        path = WORK / f"{obs_id}_cal.asdf"
        try:
            status, msg = ("COMPLETE", None) if path.exists() else ("ERROR", None)
            for attempt in range(0 if path.exists() else 3):
                try:
                    status, msg, _ = MastMissions(mission="roman").download_file(path.name, local_path=str(path))
                    if status == "COMPLETE":
                        break
                except Exception as exc:  # noqa: BLE001
                    status, msg = "ERROR", exc
                time.sleep(5)
            if status != "COMPLETE":
                print(f"uebersprungen: {obs_id}: {msg}", flush=True)
                continue
            dm = open_roman_asdf(path)
            data = np.array(dm.data, dtype=np.float32)
            data -= np.nanmedian(data)
            wcs = dm.meta.wcs
            # Pixelposition ueber die Umkehrung der lokalen linearen WCS.
            cat = pd.read_csv(WORK / f"{obs_id}.csv")
            cx = (cat.ra - ra0) * np.cos(np.radians(dec0)) * 3600
            cy = (cat.dec - dec0) * 3600
            design = np.c_[cx, cy, np.ones(len(cat)), cx**2, cx * cy, cy**2]
            ax = np.linalg.lstsq(design, cat.x, rcond=None)[0]
            ay = np.linalg.lstsq(design, cat.y, rcond=None)[0]
            del wcs
            for obj, mjd in items:
                px, py = fits[obj]
                h = (mjd - t0) * 24
                for store, hh in ((moving, h), (fixed, (table.mjd_mid[obj] - t0) * 24)):
                    u, v = np.polyval(px, hh), np.polyval(py, hh)
                    d = np.array([u, v, 1, u * u, u * v, v * v])
                    x, y = int(round(d @ ax)), int(round(d @ ay))
                    if HALF <= x < 4088 - HALF and HALF <= y < 4088 - HALF:
                        store[obj].append(data[y - HALF : y + HALF + 1, x - HALF : x + HALF + 1].copy())
        finally:
            if path.exists() and not os.environ.get("KEEP_FRAMES"):
                os.remove(path)

    snr = []
    yy, xx = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1]
    r = np.hypot(xx, yy)
    fig, axes = plt.subplots(len(rows), 2, figsize=(4, 2 * len(rows)), squeeze=False)
    for obj in range(len(rows)):
        # Ein Stapel bleibt leer, wenn die Position ausserhalb des Detektors liegt.
        empty = np.full((2 * HALF + 1, 2 * HALF + 1), np.nan)
        images = [np.nanmedian(s, axis=0) if s else empty for s in (moving[obj], fixed[obj])]
        ring = images[0][(r > 12) & (r <= HALF)]
        noise = 1.4826 * np.nanmedian(np.abs(ring - np.nanmedian(ring)))
        noise = noise if np.isfinite(noise) and noise > 0 else 1.0
        core = images[0][r <= 3] - np.nanmedian(ring)
        snr.append(np.nansum(core) / (noise * np.sqrt(core.size)))
        for ax_, image, label in zip(axes[obj], images, ("mitbewegt", "feststehend")):
            ax_.imshow(image, origin="lower", cmap="gray", vmin=-2 * noise, vmax=max(10 * noise, np.nan_to_num(np.nanpercentile(images[0], 99))))
            ax_.set_title(f"#{obj} {label}", fontsize=8)
            ax_.axis("off")
    table["stack_snr"] = snr
    fig.tight_layout()
    fig.savefig(PNG, dpi=90)
    table.to_csv(OBJECTS, index=False)
    print(table.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
