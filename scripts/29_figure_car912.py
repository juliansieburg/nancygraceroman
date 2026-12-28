#!/usr/bin/env python3
"""Uebersichtsbild ausgewaehlter Lichtkurven aus der CAR-912-Suche
(nach 25_extract_car912.py, 26_search_car912.py, 27_candidates_car912.py).

Ergebnis: data/roman_car912_lichtkurven.png
"""
import importlib.util
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("search", Path(__file__).with_name("26_search_car912.py"))
search = importlib.util.module_from_spec(spec)
spec.loader.exec_module(search)

PANELS = [  # (Block, Detektor, Stern, Ueberschrift)
    (2, "wfi14", 4290, "Doppelstern in Beruehrung, Periode 5,6 h (neu)"),
    (1, "wfi02", 3550, "Bedeckungssystem mit ungleichen Minima (neu)"),
    (2, "wfi15", 13370, "Bedeckung alle 1,66 h, 30 % tief (neu)"),
    (1, "wfi08", 28, "tiefe Bedeckung, 42 % (neu)"),
    (1, "wfi02", 12688, "einzelne flache Senke, 3,4 % (Begleiter unbekannt)"),
    (2, "wfi18", 6077, "Helligkeitsausbruch (Flare)"),
    (2, "wfi09", 352, "pulsierender Stern, Periode 1,08 h (neu)"),
    (2, "wfi14", 1445, "Gegenprobe: bekannter SX-Phe-Stern, 1,19 h"),
]


def main() -> None:
    cand = pd.read_csv(ROOT / "data" / "roman_car912_candidates.csv")
    fig, axes = plt.subplots(len(PANELS), 1, figsize=(11, 2.1 * len(PANELS)))
    for ax, (block, det, star, title) in zip(axes, PANELS):
        data = np.load(search.WORK / f"b{block}_{det}.npz")
        rel, median = search.relative_flux(data)
        curve = search.clean(rel, search.noise(rel, median)[0])[:, star]
        hours = (data["mjd"] - data["mjd"][0]) * 24
        ax.plot(hours, curve, ".", ms=3, color="#1f4e79")
        row = cand[(cand.block == block) & (cand.det == det) & (cand.star == star)]
        where = f"RA {row.ra.iloc[0]:.5f}  Dec {row.dec.iloc[0]:+.5f}" if len(row) else ""
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_title(where, loc="right", fontsize=8, color="0.4")
        ax.set_ylabel("rel. Helligkeit", fontsize=8)
        ax.tick_params(labelsize=7)
    axes[-1].set_xlabel("Stunden seit Blockbeginn")
    plt.tight_layout()
    plt.savefig(ROOT / "data" / "roman_car912_lichtkurven.png", dpi=130)


if __name__ == "__main__":
    main()
