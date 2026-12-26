#!/usr/bin/env python3
"""Uebersichtstafel: je fernem Objekt der mitbewegte Stapel aller Bilder
(F106/F158 nach Abzug des Ortsfesten). Braucht die Zwischenspeicher aus
18_distance_p1083.py."""
import pickle
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.ndimage import shift  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1083"


def on_sky(r, num, corner):
    c = r[num]
    im = shift(np.nan_to_num(c["cut"]), (-c["shift"][1], -c["shift"][0]), order=3)
    out, n = np.full(im.shape, np.nan, np.float32), im.shape[0]
    dx, dy = c["corner"][0] - corner[0], c["corner"][1] - corner[1]
    out[max(0, dy) : min(n, n + dy), max(0, dx) : min(n, n + dx)] = im[max(0, -dy) : min(n, n - dy), max(0, -dx) : min(n, n - dx)]
    return out


def stack(results, num):
    images = []
    for filt in ("F146", "F106", "F158"):
        have = [r for r in results if r["filt"] == filt and num in r]
        for r in have:
            c = r[num]
            image = np.nan_to_num(c["cut"])
            if filt != "F146":
                template = np.nanmedian([on_sky(o, num, c["corner"]) for o in have], axis=0)
                image = image - shift(np.nan_to_num(template), (c["shift"][1], c["shift"][0]), order=3)
            images.append(shift(image, (-c["pred"][1], -c["pred"][0]), order=3))
    return np.median(images, axis=0)[25:56, 25:56]


def main() -> None:
    table = pd.read_csv(ROOT / "data" / "roman_p1083_distant_objects.csv").sort_values("ab_f158")
    stacks = {}
    for cache in sorted(WORK.glob("astrometry_cache_wfi*.pkl")):
        det = cache.name.split("_")[2]
        wanted = table[table.detektor == det].object
        if len(wanted):
            results = pickle.load(cache.open("rb"))[2]
            for num in wanted:
                stacks[det, num] = stack(results, num)

    cols = 6
    rows = -(-len(table) // cols)
    fig, axes = plt.subplots(rows, cols, figsize=(2 * cols, 2.2 * rows), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, o in zip(axes.flat, table.itertuples()):
        image = stacks[o.detektor, o.object]
        noise = 1.4826 * np.median(np.abs(image - np.median(image)))
        ax.imshow(image, origin="lower", cmap="gray", vmin=-2 * noise, vmax=max(8 * noise, 0.8 * image[12:19, 12:19].max()))
        ax.set_title(f"{o.detektor[3:]}/{o.object}  {o.ab_f158:.1f} mag", fontsize=9)
    fig.tight_layout()
    fig.savefig(ROOT / "data" / "roman_p1083_distant_objects.png", dpi=130)


if __name__ == "__main__":
    main()
