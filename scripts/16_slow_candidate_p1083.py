#!/usr/bin/env python3
"""Differenzbild-Test fuer das langsame Objekt (Nr. 13, WFI01).

Die Ausrichtung ist ueber alle Aufnahmen praktisch identisch (kein Dithering).
Das Medianbild eines Filters enthaelt deshalb alles Ortsfeste; nach dessen
Abzug werden die Bilder entlang der vorhergesagten Bahn mitbewegt gemittelt.
Gespeichert werden die Ausschnitte (.npz) und ein Vergleichsbild.
"""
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
from scipy.ndimage import shift as subshift  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1083"
NPZ = WORK / "candidate13_cutouts.npz"
PNG = ROOT / "data" / "roman_p1083_candidate13.png"
HALF = 110


def main() -> None:
    o = pd.read_csv(ROOT / "data" / "roman_p1083_crossmatch_wfi01.csv").set_index("object").loc[13]
    cosd = np.cos(np.radians(o.dec_mid))
    vu = o.speed_arcsec_per_hour * np.sin(np.radians(o.pa_deg))
    vv = o.speed_arcsec_per_hour * np.cos(np.radians(o.pa_deg))

    frames = []
    for path in WORK.glob("*_wfi01_*.csv"):
        head = pd.read_csv(path, usecols=["mjd", "filter"], nrows=1)
        frames.append((head.mjd[0], head["filter"][0], path.stem))
    frames = pd.DataFrame(frames, columns=["mjd", "filter", "obs_id"]).sort_values("mjd")
    pick = []
    for filt, n in (("F146", 4), ("F106", 24), ("F158", 24)):
        s = frames[frames["filter"] == filt]
        pick.append(s.iloc[np.unique(np.linspace(0, len(s) - 1, n).astype(int))])
    pick = pd.concat(pick)

    # Feste Pixelmitte: Objektposition zur Mitte, aus dem Katalog des ersten Bildes.
    cat = pd.read_csv(WORK / f"{pick.obs_id.iloc[0]}.csv")
    u, v = (cat.ra - o.ra_mid) * cosd * 3600, (cat.dec - o.dec_mid) * 3600
    near = np.hypot(u, v) < 60
    design = np.c_[u[near], v[near], np.ones(near.sum())]
    ax = np.linalg.lstsq(design, cat.x[near], rcond=None)[0]
    ay = np.linalg.lstsq(design, cat.y[near], rcond=None)[0]
    cx, cy = int(round(ax[2])), int(round(ay[2]))

    cuts, meta = [], []
    for row in pick.itertuples():
        path = WORK / f"{row.obs_id}_cal.asdf"
        for _ in range(3):
            try:
                status, _, _ = MastMissions(mission="roman").download_file(path.name, local_path=str(path))
                if status == "COMPLETE":
                    break
            except Exception as exc:  # noqa: BLE001
                print(exc, flush=True)
            time.sleep(5)
        if not path.exists():
            continue
        try:
            dm = open_roman_asdf(path)
            cut = np.array(dm.data[cy - HALF : cy + HALF + 1, cx - HALF : cx + HALF + 1], dtype=np.float32)
        finally:
            os.remove(path)
        cuts.append(cut - np.nanmedian(cut))
        meta.append((row.mjd, row.filter))
    mjd = np.array([m[0] for m in meta])
    filt = np.array([m[1] for m in meta])
    cuts = np.array(cuts)
    np.savez_compressed(NPZ, cuts=cuts, mjd=mjd, filt=filt, ax=ax, ay=ay, center=(cx, cy))

    # Verschiebung in Pixeln relativ zur Position bei mjd_mid.
    hours = (mjd - o.mjd_mid) * 24
    dx = (ax[0] * vu + ax[1] * vv) * hours
    dy = (ay[0] * vu + ay[1] * vv) * hours
    ox, oy = ax[2] - cx, ay[2] - cy

    static = {f: np.nanmedian(cuts[filt == f], axis=0) for f in ("F106", "F158")}
    # F146 umfasst nur 0,35 h (Objekt steht fast); als Ortsfest-Referenz dient das skalierte F158-Bild.
    ratio = 2.5
    static["F146"] = ratio * static["F158"]

    yy, xx = np.mgrid[-30:31, -30:31]
    r = np.hypot(xx, yy)
    fig, axes = plt.subplots(3, 3, figsize=(9, 9))
    for row, f in enumerate(("F146", "F106", "F158")):
        sel = np.where(filt == f)[0]
        raw, diff = [], []
        for i in sel:
            for store, img in ((raw, cuts[i]), (diff, cuts[i] - static[f])):
                moved = subshift(np.nan_to_num(img), (-(oy + dy[i]), -(ox + dx[i])), order=1)
                store.append(moved[HALF - 30 : HALF + 31, HALF - 30 : HALF + 31])
        stacks = [np.median(raw, axis=0), np.median(diff, axis=0), static[f][HALF - 30 : HALF + 31, HALF - 30 : HALF + 31]]
        core = lambda img, x0, y0: img[np.hypot(xx - x0, yy - y0) <= 2.5].mean()  # noqa: E731
        offs = np.array([core(stacks[1], a, b) for a in range(-25, 26, 7) for b in range(-25, 26, 7) if np.hypot(a, b) >= 12])
        noise = 1.4826 * np.median(np.abs(offs - np.median(offs)))
        snr = (core(stacks[1], 0, 0) - np.median(offs)) / noise
        yx = np.unravel_index(np.argmax(np.where(r <= 4, stacks[1], -np.inf)), r.shape)
        print(f"{f}: {len(sel)} Bilder, mittlere Zeit {hours[sel].mean():+.1f} h, SNR Differenz {snr:.1f}, "
              f"Maximum bei ({yx[1] - 30:+d}, {yx[0] - 30:+d}) Pixel")
        for ax_, img, label in zip(axes[row], stacks, ("mitbewegt", "mitbewegt, Ortsfestes abgezogen", "ortsfest")):
            s = 1.4826 * np.median(np.abs(img - np.median(img)))
            ax_.imshow(img, origin="lower", cmap="gray", vmin=-2 * s, vmax=8 * s)
            ax_.plot(30, 30, "o", mfc="none", mec="yellow", ms=22)
            ax_.set_title(f"{f}: {label}", fontsize=9)
            ax_.axis("off")
    fig.tight_layout()
    fig.savefig(PNG, dpi=100)


if __name__ == "__main__":
    main()
