#!/usr/bin/env python3
"""Auffaelligkeiten in den CAR-912-Lichtkurven suchen (nach 25_extract_car912.py).

Gesucht wird nach (a) periodischer Helligkeitsaenderung, (b) einzelnen
Einbruechen oder Anstiegen (Bedeckung, Transit, Flare) und (c) ungewoehnlich
grosser Streuung. Als Gegenprobe wird auch nach der Spiegelung gesucht
(Anstiege gegen Einbrueche) und kuenstliche Transits werden eingebaut.

Aufruf: python scripts/26_search_car912.py
Ergebnis: downloads/car912/stats.csv (alle Sterne), inject.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "car912"
FREQS = np.arange(1.4, 72.0, 0.15)  # pro Tag: Perioden 20 min bis 17 h
DURATIONS_H = (0.4, 0.7, 1.1, 1.8, 2.8)
RNG = np.random.default_rng(912)


def relative_flux(d):
    """Helligkeit relativ zum eigenen Median, um Bild- und Ortseffekte bereinigt."""
    flux = d["flux"].astype(np.float64)
    med = np.nanmedian(flux, axis=0)
    med[~(med > 3)] = np.nan
    r = flux / med
    order = np.argsort(np.nan_to_num(med))[::-1]
    good = order[len(order) // 50 : len(order) // 4]
    r /= np.nanmedian(r[:, good], axis=1)[:, None]
    # oertliche Korrektur in 8x8 Feldern
    cell = (np.clip(d["x"] // 511, 0, 7) * 8 + np.clip(d["y"] // 511, 0, 7)).astype(int)
    for c in np.unique(cell):
        members = np.nonzero(cell == c)[0]
        ref = members[np.isin(members, good)]
        if ref.size >= 15:
            r[:, members] /= np.nanmedian(r[:, ref], axis=1)[:, None]
    # Dither: das Teleskop wiederholt wenige Positionen, auf jeder trifft ein
    # Stern dieselben Pixel. Je Stern und Position den Versatz abziehen.
    r = np.where(np.isfinite(r), r, np.nan)
    pos = positions(d)
    base = np.nanmedian(r, axis=0)
    for k in np.unique(pos):
        r[pos == k] -= np.nanmedian(r[pos == k], axis=0) - base
    return (r - common_modes(r, good)).astype(np.float32), med


def positions(d):
    """Nummer der Dither-Position je Bild."""
    seen, label = [], []
    for x, y in zip(d["coef"][:, 0, 0] - 2044, d["coef"][:, 0, 1] - 2044):
        for k, (a, b) in enumerate(seen):
            if abs(x - a) < 0.25 and abs(y - b) < 0.25:
                break
        else:
            seen.append((x, y))
            k = len(seen) - 1
        label.append(k)
    return np.array(label)


def common_modes(r, good, n=3):
    """Gemeinsame Schwankungen vieler Sterne (Hauptkomponenten der Vergleichssterne)."""
    base = np.nanmedian(r, axis=0)
    dev = np.nan_to_num(r - base)
    ref = np.clip(dev[:, good], -0.05, 0.05)
    ref /= np.maximum(ref.std(axis=0), 1e-4)
    u = np.linalg.svd(ref, full_matrices=False)[0][:, :n]
    coef = u.T @ np.clip(dev, -0.1, 0.1)
    return u @ coef


def noise(r, med):
    """Streuung je Stern (aus Nachbarpunkten) und typische Streuung bei dieser Helligkeit."""
    sigma = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r, axis=0)), axis=0)
    point = 1.4826 * np.nanmedian(np.abs(np.diff(r, axis=0)), axis=0) / np.sqrt(2)
    order = np.argsort(np.nan_to_num(med))
    typical = np.empty_like(sigma)
    values = pd.Series(sigma[order]).rolling(301, center=True, min_periods=50).median().to_numpy()
    typical[order] = values
    return sigma, point, typical


def clean(r, sigma):
    """Einzelne Ausreisser (kosmische Teilchen) entfernen, zusammenhaengende bleiben."""
    z = (r - np.nanmedian(r, axis=0)) / sigma
    spike = np.abs(z) > 5
    lonely = spike.copy()
    lonely[1:] &= ~(np.abs(z[:-1]) > 3)
    lonely[:-1] &= ~(np.abs(z[1:]) > 3)
    out = r.copy()
    out[lonely] = np.nan
    return out


def periodogram(t, y):
    """Bester Anteil der Varianz, den eine Sinusschwingung erklaert, je Stern."""
    y = np.nan_to_num(y - np.nanmean(y, axis=0)).astype(np.float32)
    total = (y**2).sum(axis=0)
    total[total == 0] = np.nan
    best, freq = np.zeros(y.shape[1]), np.zeros(y.shape[1])
    for start in range(0, FREQS.size, 40):
        f = FREQS[start : start + 40]
        phase = 2 * np.pi * np.outer(f, t)
        basis = np.stack([np.cos(phase), np.sin(phase)], axis=2)
        basis -= basis.mean(axis=1, keepdims=True)
        q = np.linalg.qr(basis)[0].astype(np.float32)
        power = sum((q[:, :, k] @ y) ** 2 for k in (0, 1)) / total
        i = np.nanargmax(np.nan_to_num(power), axis=0)
        value = np.nan_to_num(power)[i, np.arange(y.shape[1])]
        better = value > best
        best[better], freq[better] = value[better], f[i[better]]
    return best, freq


def boxes(t, z):
    """Staerkster zusammenhaengender Einbruch und Anstieg (in Sigma)."""
    step = np.median(np.diff(t)) * 24
    z0 = np.nan_to_num(np.clip(z, -8, 8)).astype(np.float32)
    have = np.isfinite(z).astype(np.float32)
    zero = np.zeros((1, z.shape[1]), np.float32)
    cz, cn = np.vstack([zero, np.cumsum(z0, 0)]), np.vstack([zero, np.cumsum(have, 0)])
    n_star = z.shape[1]
    out = {k: np.zeros(n_star) for k in ("dip", "up", "dip_start", "dip_len", "up_start", "up_len")}
    for hours in DURATIONS_H:
        w = max(int(round(hours / step)), 3)
        n = cn[w:] - cn[:-w]
        s = (cz[w:] - cz[:-w]) / np.sqrt(np.maximum(n, 1))
        s[n < 0.7 * w] = 0
        for key, sign in (("dip", -1), ("up", 1)):
            i = np.argmax(sign * s, axis=0)
            value = sign * s[i, np.arange(n_star)]
            better = value > out[key]
            out[key][better], out[f"{key}_start"][better], out[f"{key}_len"][better] = value[better], i[better], w
    return out


def analyse(t, r, sigma):
    r = clean(r, sigma)
    z = (r - np.nanmedian(r, axis=0)) / sigma
    out = boxes(t, z)
    out["power"], out["freq"] = periodogram(t, r)
    depth, outside = np.full(r.shape[1], np.nan), np.full(r.shape[1], np.nan)
    for j in np.nonzero(out["dip"] > 6)[0]:
        a, w = int(out["dip_start"][j]), int(out["dip_len"][j])
        inside = np.zeros(len(t), bool)
        inside[a : a + w] = True
        depth[j] = np.nanmedian(r[~inside, j]) - np.nanmedian(r[inside, j])
        rest = r[~inside, j]
        outside[j] = 1.4826 * np.nanmedian(np.abs(rest - np.nanmedian(rest))) / sigma[j]
    out["depth"], out["outside"] = depth, outside
    return out


def inject(t, r, sigma, badfrac, n=200):
    """Kuenstliche Transits (1,5 h, 2 % und 1 % tief) und wie oft sie gefunden werden."""
    usable = np.nonzero(np.isfinite(sigma) & (sigma < 0.05) & (badfrac < 0.05))[0]
    rows = []
    for depth in (0.01, 0.02, 0.05):
        pick = RNG.choice(usable, min(n, usable.size), replace=False)
        fake = r[:, pick].copy()
        start = RNG.uniform(t[0], t[-1] - 1.5 / 24, pick.size)
        for k in range(pick.size):
            fake[(t >= start[k]) & (t < start[k] + 1.5 / 24), k] -= depth
        found = boxes(t, (clean(fake, sigma[pick]) - np.nanmedian(fake, 0)) / sigma[pick])["dip"] > 10
        rows += [{"depth": depth, "sigma": s, "found": bool(f)} for s, f in zip(sigma[pick], found)]
    return rows


def main() -> None:
    stats, injected = [], []
    for path in sorted(WORK.glob("b?_wfi??.npz")):
        block, det = int(path.stem[1]), path.stem.split("_")[1]
        d = np.load(path)
        r, med = relative_flux(d)
        sigma, point, typical = noise(r, med)
        t = d["mjd"]
        res = analyse(t, r, sigma)
        frame = pd.DataFrame({
            "block": block, "det": det, "star": np.arange(med.size), "ra": d["ra"], "dec": d["dec"],
            "x": d["x"], "y": d["y"], "badfrac": d["badfrac"], "flux": med, "sigma": sigma, "point": point, "typical": typical, **res,
        })
        stats.append(frame[np.isfinite(frame.flux) & (frame.sigma > 0)])
        injected += inject(t, r, sigma, d["badfrac"])
        print(path.stem, "fertig", flush=True)
    pd.concat(stats).to_csv(WORK / "stats.csv", index=False, float_format="%.7g")
    inj = pd.DataFrame(injected)
    inj.to_csv(WORK / "inject.csv", index=False)
    inj["streuung"] = pd.cut(inj.sigma, [0, 0.011, 0.016, 0.03, 0.05], labels=["<1,1%", "1,1-1,6%", "1,6-3%", "3-5%"])
    print(inj.groupby(["depth", "streuung"], observed=True).found.mean().unstack().round(2))


if __name__ == "__main__":
    main()
