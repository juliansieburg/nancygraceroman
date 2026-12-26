#!/usr/bin/env python3
"""Bewegte Objekte in den Katalogen aus 11_extract_p1083.py verknuepfen.

1. Bilder astrometrisch aufeinander registrieren.
2. Alles Ortsfeste entfernen (gleiche Position in Bildern, die mehr als
   STATIC_HOURS auseinanderliegen).
3. Aus Paaren benachbarter Bilder Startspuren bilden und linear verlaengern.
4. Kontrollen: kuenstlich eingesetzte Objekte (Wiederfindrate) und
   vertauschte Aufnahmezeiten (Zufallsspuren).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1083"
DETECTOR = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
OUT_CSV = ROOT / "data" / f"roman_p1083_tracks_{DETECTOR}.csv"
OUT_POINTS = ROOT / "data" / f"roman_p1083_track_points_{DETECTOR}.csv"

STATIC_ARCSEC = 0.25
STATIC_HOURS = 1.5
MIN_SPEED, MAX_SPEED = 0.3, 100.0  # Bogensekunden pro Stunde
TOL = 0.35  # Bogensekunden
MIN_HITS = 12
MAX_RMS = 0.18


def load() -> tuple[list[pd.DataFrame], float, float]:
    frames = [pd.read_csv(p) for p in sorted(WORK.glob(f"*_{DETECTOR}_*.csv"))]
    frames.sort(key=lambda f: f.mjd.iloc[0])
    ra0 = np.median(frames[0].ra)
    dec0 = np.median(frames[0].dec)
    for i, f in enumerate(frames):
        f["x_as"] = (f.ra - ra0) * np.cos(np.radians(dec0)) * 3600
        f["y_as"] = (f.dec - dec0) * 3600
        f["t"] = (f.mjd - frames[0].mjd.iloc[0]) * 24
        f["frame"] = i
    return frames, ra0, dec0


def register(frames: list[pd.DataFrame]) -> None:
    ref = frames[0].nlargest(1500, "flux")
    ref = ref[ref.elongation < 1.5]
    xy = ref[["x_as", "y_as"]].to_numpy()
    tree = cKDTree(xy)
    bad = []
    for i, f in enumerate(frames[1:], start=1):
        bright = f.nlargest(1500, "flux")[["x_as", "y_as"]].to_numpy()
        dist, idx = tree.query(bright, distance_upper_bound=1.0)
        ok = np.isfinite(dist)
        if ok.sum() < 50:
            print(f"Bild bei MJD {f.mjd.iloc[0]:.4f} ausgelassen: nur {ok.sum()} gemeinsame Sterne", flush=True)
            bad.append(i)
            continue
        shift = np.median(bright[ok] - xy[idx[ok]], axis=0)
        f["x_as"] -= shift[0]
        f["y_as"] -= shift[1]
    # Einzelne fehlausgerichtete Bilder weglassen; viele davon waeren ein echter Fehler.
    if len(bad) > 5:
        raise RuntimeError("Zu viele Bilder ohne gemeinsame Sterne")
    for i in reversed(bad):
        del frames[i]
    for i, f in enumerate(frames):
        f["frame"] = i


def remove_static(frames: list[pd.DataFrame]) -> list[pd.DataFrame]:
    allp = pd.concat(frames, ignore_index=True)
    tree = cKDTree(allp[["x_as", "y_as"]].to_numpy())
    t = allp.t.to_numpy()
    neighbours = tree.query_ball_point(tree.data, STATIC_ARCSEC, workers=-1)
    static = np.array([np.ptp(t[n]) > STATIC_HOURS for n in neighbours])

    # Umgebung heller Sterne (Beugungsspitzen, Halos) ausschliessen.
    bright = allp[static & (allp.flux > np.quantile(allp.flux[static], 0.98))]
    radius = np.clip(1.0 * (bright.area.to_numpy() / np.pi) ** 0.5 * 0.11 * 2, 1.0, 20.0)
    for (bx, by), r in zip(bright[["x_as", "y_as"]].to_numpy(), radius):
        static[tree.query_ball_point((bx, by), r)] = True

    rest = allp[~static]
    return [rest[rest.frame == i].reset_index(drop=True) for i in range(len(frames))]


def fit(t, x, y):
    px, py = np.polyfit(t, x, 1), np.polyfit(t, y, 1)
    rms = np.sqrt(np.mean((x - np.polyval(px, t)) ** 2 + (y - np.polyval(py, t)) ** 2))
    return px, py, rms


def link(moving: list[pd.DataFrame]) -> list[dict]:
    xy = [f[["x_as", "y_as"]].to_numpy() for f in moving]
    trees = [cKDTree(a) if len(a) else None for a in xy]
    times = np.array([f.t.iloc[0] if len(f) else np.nan for f in moving])
    used = [np.zeros(len(a), bool) for a in xy]
    tracks = []
    n = len(moving)
    for gap in (1, 2, 3, 5):
        for a in range(n - gap):
            b = a + gap
            if trees[a] is None or trees[b] is None:
                continue
            dt = times[b] - times[a]
            if not 0 < dt < 0.6:
                continue
            for i, near in enumerate(trees[b].query_ball_point(xy[a], MAX_SPEED * dt)):
                for j in near:
                    if used[a][i] or used[b][j]:
                        continue
                    speed = np.linalg.norm(xy[b][j] - xy[a][i]) / dt
                    if speed < MIN_SPEED:
                        continue
                    track = grow(a, i, b, j, xy, trees, times, used)
                    if track:
                        tracks.append(track)
                        for k, m in track["members"]:
                            used[k][m] = True
    return tracks


def grow(a, i, b, j, xy, trees, times, used):
    members = {a: i, b: j}
    order = sorted(range(len(times)), key=lambda k: abs(times[k] - times[a]))
    ks = [a, b]
    px = np.polyfit(times[ks], [xy[k][members[k]][0] for k in ks], 1)
    py = np.polyfit(times[ks], [xy[k][members[k]][1] for k in ks], 1)
    misses = 0
    for k in order:
        if k in members or trees[k] is None:
            continue
        span = np.ptp(times[list(members)])
        ahead = max(0.0, times[k] - times[list(members)].max(), times[list(members)].min() - times[k])
        # Die Geschwindigkeit ist anfangs ungenau: Suchradius waechst mit der Extrapolation.
        tol = TOL + 0.15 * ahead / max(span, 0.05)
        dist, m = trees[k].query((np.polyval(px, times[k]), np.polyval(py, times[k])))
        if dist > min(tol, 1.5) or used[k][m]:
            misses += 1
            if len(members) < 4 and misses > 6:
                return None
            continue
        members[k] = m
        ks = sorted(members)
        t = times[ks]
        px = np.polyfit(t, [xy[q][members[q]][0] for q in ks], 1)
        py = np.polyfit(t, [xy[q][members[q]][1] for q in ks], 1)
    if len(members) < MIN_HITS:
        return None
    ks = sorted(members)
    t = times[ks]
    x = np.array([xy[k][members[k]][0] for k in ks])
    y = np.array([xy[k][members[k]][1] for k in ks])
    px, py, rms = fit(t, x, y)
    speed = np.hypot(px[0], py[0])
    if rms > MAX_RMS or not MIN_SPEED <= speed <= MAX_SPEED:
        return None
    return {"members": [(k, members[k]) for k in ks], "px": px, "py": py, "rms": rms, "speed": speed}


def inject(moving: list[pd.DataFrame], n: int, rng) -> tuple[list[pd.DataFrame], pd.DataFrame]:
    """Kuenstliche Objekte als Katalogeintraege: 80 % Nachweis je Bild, 0.04" Streuung."""
    xy = pd.concat(moving)[["x_as", "y_as"]]
    lo, hi = xy.quantile(0.1).to_numpy(), xy.quantile(0.9).to_numpy()
    speed = np.exp(rng.uniform(np.log(0.5), np.log(60), n))
    angle = rng.uniform(0, 2 * np.pi, n)
    start = rng.uniform(lo, hi, (n, 2))
    tmid = max(f.t.max() for f in moving if len(f)) / 2
    out = []
    for f in moving:
        if len(f) == 0:
            out.append(f)
            continue
        t = f.t.iloc[0]
        seen = rng.random(n) < 0.8
        fake = pd.DataFrame(
            {
                "x_as": start[:, 0] + speed * np.cos(angle) * (t - tmid) + rng.normal(0, 0.04, n),
                "y_as": start[:, 1] + speed * np.sin(angle) * (t - tmid) + rng.normal(0, 0.04, n),
                "t": t,
                "fake": np.arange(n),
            }
        )[seen]
        out.append(pd.concat([f, fake], ignore_index=True))
    return out, pd.DataFrame({"speed": speed})


def main() -> None:
    frames, ra0, dec0 = load()
    print(f"{len(frames)} Bilder, {sum(map(len, frames))} Detektionen")
    register(frames)
    moving = remove_static(frames)
    print(f"Nicht ortsfest: {sum(map(len, moving))} (Median je Bild {int(np.median([len(m) for m in moving]))})")

    tracks = link(moving)
    print(f"Spuren mit >= {MIN_HITS} Detektionen: {len(tracks)}")

    rng = np.random.default_rng(1083)
    faked, truth = inject(moving, 100, rng)
    found = set()
    for tr in link(faked):
        ids = [faked[k].fake.iloc[m] for k, m in tr["members"] if "fake" in faked[k]]
        ids = pd.Series(ids).dropna()
        if len(ids) > 0.7 * len(tr["members"]):
            found.add(int(ids.mode().iloc[0]))
    print(f"Kontrolle 1, kuenstliche Objekte wiedergefunden: {len(found)}/100")

    order = rng.permutation(len(moving))
    shuffled = [moving[k].assign(t=moving[i].t.iloc[0]) if len(moving[i]) else moving[k] for i, k in enumerate(order)]
    print(f"Kontrolle 2, Spuren bei vertauschten Zeiten: {len(link(shuffled))}")

    rows, points = [], []
    for num, tr in enumerate(sorted(tracks, key=lambda tr: -len(tr["members"]))):
        p = pd.DataFrame([moving[k].iloc[m] for k, m in tr["members"]])
        p["track"] = num
        points.append(p)
        rows.append(
            {
                "track": num,
                "n": len(p),
                "speed_arcsec_per_hour": tr["speed"],
                "angle_deg": np.degrees(np.arctan2(tr["px"][0], tr["py"][0])) % 360,
                "rms_arcsec": tr["rms"],
                "hours": np.ptp(p.t),
                "filters": "+".join(sorted(p["filter"].unique())),
                "ra_mean": p.ra.mean(),
                "dec_mean": p.dec.mean(),
                "flux_median": p.flux.median(),
                "elongation_median": p.elongation.median(),
            }
        )
    if rows:
        table = pd.DataFrame(rows)
        table.to_csv(OUT_CSV, index=False)
        pd.concat(points).to_csv(OUT_POINTS, index=False)
        print(table.round(3).to_string(index=False, max_rows=60))


if __name__ == "__main__":
    main()
