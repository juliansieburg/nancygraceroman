#!/usr/bin/env python3
"""Gegenprobe fuer ausgewaehlte Quellen aus CAR-912 mit ALLEN Einzelbildern,
also auch mit der in 25_extract_car912.py ungenutzten Haelfte.

Je Quelle: Helligkeit mit drei Blendengroessen und ein ausgerichteter Ausschnitt
(31x31 Pixel) je Bild, um spaeter zu sehen, welcher Stern sich aendert.

Aufruf: python scripts/28_followup_car912.py <frames.csv> <Nummer> [...]
Nummer = Zeile in data/roman_car912_candidates.csv (ab 0).
Ergebnis: downloads/car912/follow_<Nummer>.npz
"""
import importlib.util
import sys
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ex", Path(__file__).with_name("25_extract_car912.py"))
ex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ex)
RADII = (1.5, 3.0, 5.0)


def aperture(img, grid, x, y, radius):
    cut, gx, gy = ex.stamps(img, x, y, int(radius) + 2)
    w = np.clip(radius + 0.5 - np.hypot(gx, gy), 0, 1)
    return (np.where(w > 0, cut - ex.bg_at(grid, x, y)[:, None, None], 0.0) * w).sum(axis=(1, 2))


def main() -> None:
    frames = pd.read_csv(sys.argv[1])
    frames["det"] = frames.obs_id.str.extract(r"_(wfi\d\d)_")[0]
    frames["block"] = np.where(frames.t_min < frames.t_min.min() + 10, 1, 2)
    mid = frames.groupby(["block", "det"])[["s_ra", "s_dec"]].transform("median")
    frames = frames[((frames[["s_ra", "s_dec"]] - mid).abs() < 0.01).all(axis=1)]
    cand = pd.read_csv(ROOT / "data" / "roman_car912_candidates.csv")
    numbers = [int(a) for a in sys.argv[2:]]
    for (block, det), part in cand.loc[numbers].groupby(["block", "det"]):
        sub = frames[(frames.block == block) & (frames.det == det)].sort_values("t_min")
        ids = sub.obs_id.tolist()
        used = np.zeros(len(ids), bool)
        used[::ex.STEP] = True  # diese Bilder waren schon Teil der Suche
        base = np.load(ex.WORK / f"b{block}_{det}.npz")
        first = list(base["obs_id"])
        picks = [first[i] for i in np.linspace(0, len(first) - 1, 7).astype(int)]
        _, _, ref_fft, ax, ay, repair = ex.reference(picks)
        x, y = base["x"][part.star], base["y"][part.star]
        flux = np.zeros((len(ids), len(part), len(RADII)))
        cuts = np.zeros((len(ids), len(part), 31, 31), np.float32)
        off = np.arange(-15, 16)
        with ThreadPoolExecutor(12) as pool:
            pending = deque(pool.submit(ex.fetch, i) for i in ids[:14])
            for t in range(len(ids)):
                img = repair(pending.popleft().result())
                if t + 14 < len(ids):
                    pending.append(pool.submit(ex.fetch, ids[t + 14]))
                grid = ex.background(img)
                coef = ex.transform(img, grid, ref_fft, ax, ay)[0]
                px, py = ex.apply(coef, x, y)
                for k, radius in enumerate(RADII):
                    flux[t, :, k] = aperture(img, grid, px, py, radius)
                # Luecken (NaN) wuerden sich bei der Spline-Ausrichtung ausbreiten
                filled = np.nan_to_num(img, nan=float(np.median(grid)))
                for j in range(len(part)):
                    # Ausschnitt im Koordinatensystem des Referenzbilds
                    gx, gy = np.meshgrid(x[j] + off, y[j] + off)
                    qx, qy = ex.apply(coef, gx.ravel(), gy.ravel())
                    cuts[t, j] = map_coordinates(filled, [qy, qx], order=1, mode="nearest").reshape(31, 31) - np.median(grid)
        mjd = (sub.t_min + sub.t_exptime / 2 / 86400).to_numpy()
        for j, number in enumerate(part.index):
            np.savez_compressed(ex.WORK / f"follow_{number}.npz", mjd=mjd, used=used, flux=flux[:, j], cuts=cuts[:, j])
        print(f"Block {block} {det}: {len(ids)} Bilder, Quellen {list(part.index)}", flush=True)


if __name__ == "__main__":
    main()
