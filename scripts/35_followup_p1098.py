#!/usr/bin/env python3
"""Gegenprobe am Bild fuer ausgewaehlte Quellen der 48-h-Zeitserie.

Je Quelle und Aufnahme: Helligkeit mit drei Blendengroessen und ein
ausgerichteter Ausschnitt (31x31 Pixel), um zu pruefen, welcher Stern sich aendert.

Aufruf: python scripts/35_followup_p1098.py <Nummer> [...]
Nummer = Zeile in data/roman_p1098_candidates.csv (ab 0).
Ergebnis: downloads/p1098/follow_<Nummer>.npz
"""
import importlib.util
import sys
import traceback
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates


def load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(file))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


p1098 = load("p1098", "32_extract_p1098.py")
follow = load("follow", "28_followup_car912.py")
ex = p1098.ex  # mit dem Abruf ueber MAST


def run(det: str, part: pd.DataFrame) -> None:
    base = np.load(ex.WORK / f"b1_{det}.npz")
    ids = list(base["obs_id"])
    picks = [ids[i] for i in np.linspace(0, len(ids) - 1, 7).astype(int)]
    _, _, ref_fft, ax, ay, repair = ex.reference(picks)
    x, y = base["x"][part.star], base["y"][part.star]
    flux = np.zeros((len(ids), len(part), len(follow.RADII)))
    cuts = np.zeros((len(ids), len(part), 31, 31), np.float32)
    off = np.arange(-15, 16)
    with ThreadPoolExecutor(6) as pool:
        pending = deque(pool.submit(ex.fetch, i) for i in ids[:8])
        for t in range(len(ids)):
            img = repair(pending.popleft().result())
            if t + 8 < len(ids):
                pending.append(pool.submit(ex.fetch, ids[t + 8]))
            grid = ex.background(img)
            coef = ex.transform(img, grid, ref_fft, ax, ay)[0]
            px, py = ex.apply(coef, x, y)
            for k, radius in enumerate(follow.RADII):
                flux[t, :, k] = follow.aperture(img, grid, px, py, radius)
            filled = np.nan_to_num(img, nan=float(np.median(grid)))
            for j in range(len(part)):
                gx, gy = np.meshgrid(x[j] + off, y[j] + off)
                qx, qy = ex.apply(coef, gx.ravel(), gy.ravel())
                cuts[t, j] = map_coordinates(filled, [qy, qx], order=1, mode="nearest").reshape(31, 31) - np.median(grid)
    for j, number in enumerate(part.index):
        np.savez_compressed(ex.WORK / f"follow_{number}.npz", mjd=base["mjd"], flux=flux[:, j], cuts=cuts[:, j])
    print(f"{det}: Quellen {list(part.index)}", flush=True)


def main() -> None:
    cand = pd.read_csv(follow.ROOT / "data" / "roman_p1098_candidates.csv")
    for det, part in cand.loc[[int(a) for a in sys.argv[1:]]].groupby("det"):
        if all((ex.WORK / f"follow_{n}.npz").exists() for n in part.index):
            continue
        try:
            run(det, part)
        except Exception as exc:  # noqa: BLE001
            print(f"{det}: FEHLER {type(exc).__name__}: {str(exc)[:200]}", flush=True)
            traceback.print_exc()


if __name__ == "__main__":
    main()
