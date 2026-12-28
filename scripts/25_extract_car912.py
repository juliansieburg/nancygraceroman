#!/usr/bin/env python3
"""Lichtkurven fuer CAR-912 (Programm 1055, F146), alle 18 Detektoren.

Aus jeder Datei wird nur der Bildblock geladen (Range-Anfrage an den
oeffentlichen Speicher von MAST, ohne Zugangsschluessel). Je Detektor und
Beobachtungsblock: Referenzbild, Sternliste, dann Aperturphotometrie in jedem
zweiten Einzelbild.

Aufruf: python scripts/25_extract_car912.py <frames.csv> [block:detektor ...]
Ergebnis: downloads/car912/b<block>_<detektor>.npz (+ _ref.npy)
"""
import os
import re
import struct
import sys
import tempfile
import time
import traceback
import urllib.request
import warnings
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import lz4.block
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates, maximum_filter, shift

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "car912"
BASE = "https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1055/L2/"
SIDE = 4088
STEP = 2  # jedes zweite Bild
RADIUS = 3.0  # Aperturradius in Pixeln
MAX_STARS = 15000
THREADS = 8


def get(url: str, byte_range: str | None = None) -> bytes:
    headers = {"Range": f"bytes={byte_range}"} if byte_range else {}
    for attempt in range(5):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=180).read()
        except Exception:  # noqa: BLE001
            if attempt == 4:
                raise
            time.sleep(3 * (attempt + 1))


def decode(raw: bytes, expected: int) -> bytes:
    """Entpackt einen ASDF-Block mit lz4-Kompression."""
    assert raw[:4] == b"\xd3BLK", "kein ASDF-Block"
    start = 6 + struct.unpack(">H", raw[4:6])[0]
    used, size = struct.unpack(">QQ", raw[22:38])
    assert size == expected, f"unerwartete Blockgroesse {size}"
    out, pos, end = bytearray(), start, start + used
    while pos < end:
        n = struct.unpack(">I", raw[pos : pos + 4])[0]
        out += lz4.block.decompress(raw[pos + 4 : pos + 4 + n])
        pos += 4 + n
    assert len(out) == expected
    return bytes(out)


def fetch(obs_id: str, with_dq: bool = False):
    """Bild (und auf Wunsch die Qualitaetsmaske) eines Einzelbilds."""
    url = f"{BASE}{obs_id}_cal.asdf"
    tail = get(url, "-1500")
    index = [int(x) for x in re.findall(rb"- (\d+)", tail[tail.rfind(b"#ASDF BLOCK INDEX") :])]
    data = np.frombuffer(decode(get(url, f"{index[9]}-{index[10] - 1}"), SIDE * SIDE * 4), "<f4").reshape(SIDE, SIDE)
    if not with_dq:
        return data
    dq = np.frombuffer(decode(get(url, f"{index[10]}-{index[11] - 1}"), SIDE * SIDE * 4), "<u4").reshape(SIDE, SIDE)
    return data, dq


def background(img: np.ndarray) -> np.ndarray:
    """Grobes Hintergrundraster 56x56 (Kaestchen von 73 Pixeln)."""
    sub = img.reshape(56, 73, 56, 73)[:, ::3, :, ::3]
    return np.nanmedian(sub, axis=(1, 3)).astype(np.float32)


def bg_at(grid: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    return map_coordinates(grid, [(y - 36) / 73, (x - 36) / 73], order=1, mode="nearest")


def stamps(img: np.ndarray, x: np.ndarray, y: np.ndarray, half: int):
    """Ausschnitte um alle Sterne samt Abstaenden zum genauen Ort."""
    ix = np.clip(np.rint(x).astype(int), half, SIDE - 1 - half)
    iy = np.clip(np.rint(y).astype(int), half, SIDE - 1 - half)
    off = np.arange(-half, half + 1)
    cut = img[iy[:, None, None] + off[None, :, None], ix[:, None, None] + off[None, None, :]]
    gx = ix[:, None, None] + off[None, None, :] - x[:, None, None]
    gy = iy[:, None, None] + off[None, :, None] - y[:, None, None]
    return cut, gx, gy


def centroid(img, grid, x, y, half=3):
    cut, gx, gy = stamps(img, x, y, half)
    w = np.clip(np.nan_to_num(cut - bg_at(grid, x, y)[:, None, None]), 0, None)
    total = w.sum(axis=(1, 2))
    total[total == 0] = np.nan
    return x + (w * gx).sum(axis=(1, 2)) / total, y + (w * gy).sum(axis=(1, 2)) / total


def star_map(img: np.ndarray, grid: np.ndarray) -> np.ndarray:
    crop = img[1532:2556, 1532:2556] - np.nanmedian(grid)
    return np.fft.rfft2(np.clip(np.nan_to_num(crop), 0, 200))


def coarse_shift(ref_fft, img, grid):
    corr = np.fft.irfft2(star_map(img, grid) * np.conj(ref_fft), s=(1024, 1024))
    dy, dx = np.unravel_index(np.argmax(corr), corr.shape)
    return ((dx + 512) % 1024) - 512, ((dy + 512) % 1024) - 512


def transform(img, grid, ref_fft, ax, ay):
    """Affine Abbildung Referenz -> Bild, aus den Schwerpunkten heller Sterne."""
    dx, dy = coarse_shift(ref_fft, img, grid)
    px, py = ax + dx, ay + dy
    inside = (px > 8) & (px < SIDE - 9) & (py > 8) & (py < SIDE - 9)
    cx, cy = centroid(img, grid, px[inside], py[inside])
    cx, cy = centroid(img, grid, np.nan_to_num(cx), np.nan_to_num(cy))
    design = np.column_stack([np.ones(inside.sum()), ax[inside] - 2044, ay[inside] - 2044])
    good = np.isfinite(cx) & (np.hypot(cx - px[inside], cy - py[inside]) < 3)
    for _ in range(3):
        coef = np.linalg.lstsq(design[good], np.column_stack([cx, cy])[good], rcond=None)[0]
        res = np.hypot(*(design @ coef - np.column_stack([cx, cy])).T)
        rms = np.sqrt(np.median(res[good] ** 2))
        good = np.isfinite(res) & (res < max(3 * rms, 0.1))
    return coef, float(rms), int(good.sum())


def apply(coef, x, y):
    design = np.column_stack([np.ones(x.size), x - 2044, y - 2044])
    return (design @ coef).T


def photometry(img, grid, x, y):
    cut, gx, gy = stamps(img, x, y, 4)
    w = np.clip(RADIUS + 0.5 - np.hypot(gx, gy), 0, 1).astype(np.float32)
    flux = np.where(w > 0, cut - bg_at(grid, x, y)[:, None, None], 0.0)
    out = (flux * w).sum(axis=(1, 2)).astype(np.float32)
    out[(x < 8) | (x > SIDE - 9) | (y < 8) | (y > SIDE - 9)] = np.nan
    return out


# unbrauchbar, tot, heiss, flackernd (roman_datamodels.dqflags)
BAD_BITS = 1 | 1024 | 2048 | 32768


class Repair:
    """Fuellt ortsfeste fehlerhafte Pixel mit dem Mittel der guten Nachbarn."""

    def __init__(self, bad: np.ndarray):
        self.mask = bad
        inner = bad.copy()
        inner[0] = inner[-1] = False
        inner[:, 0] = inner[:, -1] = False
        self.pos = np.flatnonzero(inner)
        self.near = self.pos[:, None] + np.array([-SIDE - 1, -SIDE, -SIDE + 1, -1, 1, SIDE - 1, SIDE, SIDE + 1])
        self.good = ~bad.ravel()[self.near]
        self.count = self.good.sum(axis=1)

    def __call__(self, img: np.ndarray) -> np.ndarray:
        out = np.array(img, np.float32)
        flat = out.ravel()
        values = np.where(self.good, np.nan_to_num(flat[self.near]), 0.0).sum(axis=1)
        fill = values / np.maximum(self.count, 1)
        fill[self.count == 0] = np.nanmedian(flat[::1009])
        flat[self.pos] = fill
        return out


def reference(ids):
    """Referenzbild im Koordinatensystem des ersten Bilds und Masken."""
    frames = [fetch(i, with_dq=True) for i in ids]
    bad = sum(((dq & BAD_BITS) > 0).astype(np.uint8) for _, dq in frames) >= len(ids) - 2
    repair = Repair(bad)
    first, sat = repair(frames[0][0]), (frames[0][1] & 2) > 0
    grid = background(first)
    ref_fft = star_map(first, grid)
    # Ankersterne im ersten Bild
    peaks = (first == maximum_filter(np.nan_to_num(first), 9)) & (first - np.nanmedian(grid) > 30) & ~sat
    peaks[:40] = peaks[-40:] = False
    peaks[:, :40] = peaks[:, -40:] = False
    py, px = np.nonzero(peaks)
    order = np.argsort(first[py, px])[::-1][:600]
    ax, ay = centroid(first, grid, px[order].astype(float), py[order].astype(float))
    layers = [np.nan_to_num(first - bg_at_full(grid))]
    for raw, _ in frames[1:]:
        img = repair(raw)
        g = background(img)
        coef, _, _ = transform(img, g, ref_fft, ax, ay)
        layers.append(shift(np.nan_to_num(img - bg_at_full(g)), (-(coef[0, 1] - 2044), -(coef[0, 0] - 2044)), order=1))
    return np.median(layers, axis=0).astype(np.float32), sat, ref_fft, ax, ay, repair


def bg_at_full(grid):
    yy, xx = np.mgrid[0:SIDE:8, 0:SIDE:8]
    coarse = bg_at(grid, xx.ravel().astype(float), yy.ravel().astype(float)).reshape(yy.shape)
    return np.repeat(np.repeat(coarse, 8, axis=0), 8, axis=1)[:SIDE, :SIDE].astype(np.float32)


def find_stars(ref, sat):
    noise = 1.4826 * np.median(np.abs(ref[::4, ::4] - np.median(ref[::4, ::4])))
    peaks = (ref == maximum_filter(ref, 5)) & (ref > 15 * noise)
    peaks[:10] = peaks[-10:] = False
    peaks[:, :10] = peaks[:, -10:] = False
    py, px = np.nonzero(peaks)
    order = np.argsort(ref[py, px])[::-1]
    px, py = px[order], py[order]
    saturated = (maximum_filter(sat.astype(np.uint8), 3) > 0)[py, px]
    # Sterne sind ausgedehnt: die vier Nachbarpixel tragen Licht (sonst Pixelfehler)
    wings = (ref[py - 1, px] + ref[py + 1, px] + ref[py, px - 1] + ref[py, px + 1]) / 4 / ref[py, px]
    keep = np.nonzero(~saturated & (wings > 0.06))[0][:MAX_STARS]
    x, y, peak = px[keep].astype(float), py[keep].astype(float), ref[py[keep], px[keep]]
    flat = np.zeros((56, 56), np.float32)
    x, y = centroid(ref, flat, x, y, half=2)
    return np.nan_to_num(x), np.nan_to_num(y), peak, int(saturated.sum())


def sky_coordinates(obs_id, x, y):
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        path = os.path.join(tmp, "wcs.asdf")
        with open(path, "wb") as fh:
            fh.write(get(f"{BASE}{obs_id}_cal.asdf"))
        with asdf.open(path, memmap=False) as af:
            ra, dec = af["roman"]["meta"]["wcs"](x, y)
    return np.asarray(ra, float), np.asarray(dec, float)


def run(frames: pd.DataFrame, block: int, det: str) -> None:
    out = WORK / f"b{block}_{det}.npz"
    if out.exists():
        return
    t0 = time.time()
    sub = frames[(frames.block == block) & (frames.det == det)].sort_values("t_min").iloc[::STEP]
    ids = sub.obs_id.tolist()
    mjd = (sub.t_min + sub.t_exptime / 2 / 86400).to_numpy()
    picks = [ids[i] for i in np.linspace(0, len(ids) - 1, 7).astype(int)]
    ref, sat, ref_fft, ax, ay, repair = reference(picks)
    x, y, peak, n_sat = find_stars(ref, sat)
    flux = np.full((len(ids), x.size), np.nan, np.float32)
    coefs, quality = np.zeros((len(ids), 3, 2)), np.zeros((len(ids), 3))
    badmap, badfrac = repair.mask.astype(np.float32), np.zeros(x.size)
    with ThreadPoolExecutor(THREADS) as pool:
        pending = deque(pool.submit(fetch, i) for i in ids[: THREADS + 2])
        for t in range(len(ids)):
            img = repair(pending.popleft().result())
            if t + THREADS + 2 < len(ids):
                pending.append(pool.submit(fetch, ids[t + THREADS + 2]))
            grid = background(img)
            coef, rms, n = transform(img, grid, ref_fft, ax, ay)
            px, py = apply(coef, x, y)
            flux[t] = photometry(img, grid, px, py)
            cut, gx, gy = stamps(badmap, px, py, 2)
            badfrac += ((cut > 0) & (np.hypot(gx, gy) < 1.5)).any(axis=(1, 2)) / len(ids)
            coefs[t] = coef
            quality[t] = rms, n, np.nanmedian(grid)
    ra, dec = sky_coordinates(picks[0], x, y)
    np.save(WORK / f"b{block}_{det}_ref.npy", ref)
    np.savez(out, obs_id=np.array(ids), mjd=mjd, flux=flux, x=x, y=y, peak=peak, ra=ra, dec=dec,
             coef=coefs, quality=quality, n_saturated=n_sat, badfrac=badfrac)
    print(f"Block {block} {det}: {len(ids)} Bilder, {x.size} Sterne ({n_sat} gesaettigte ausgelassen), "
          f"Ausrichtung {np.median(quality[:, 0]):.3f} px, {time.time() - t0:.0f} s", flush=True)


def main() -> None:
    q = pd.read_csv(sys.argv[1])
    q["det"] = q.obs_id.str.extract(r"_(wfi\d\d)_")[0]
    q["visit"] = q.obs_id.str[:20]
    q["block"] = np.where(q.t_min < q.t_min.min() + 10, 1, 2)
    # nur die Hauptausrichtung jedes Blocks (bis 36 Bogensekunden Abweichung)
    # s_ra/s_dec gelten je Detektor, daher auch je Detektor vergleichen
    mid = q.groupby(["block", "det"])[["s_ra", "s_dec"]].transform("median")
    keep = ((q[["s_ra", "s_dec"]] - mid).abs() < 0.01).all(axis=1)
    q = q[keep]
    WORK.mkdir(parents=True, exist_ok=True)
    todo = [a.split(":") for a in sys.argv[2:]] or [(b, f"wfi{d:02d}") for d in range(1, 19) for b in (1, 2)]
    for block, det in todo:
        try:
            run(q, int(block), det)
        except Exception as exc:  # noqa: BLE001
            print(f"Block {block} {det}: FEHLER {type(exc).__name__}: {str(exc)[:200]}", flush=True)
            traceback.print_exc()


if __name__ == "__main__":
    main()
