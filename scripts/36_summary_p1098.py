#!/usr/bin/env python3
"""Einordnung der geprueften Quellen der 48-h-Zeitserie, Tabelle und Uebersichtsbild.

Die Einordnung (CLASSES) stammt aus der Durchsicht aller Lichtkurven und der
Gegenprobe am Bild (35_followup_p1098.py); Perioden werden um den genannten
Wert verfeinert. Gaia-DR3-Angaben ueber MAST.

Aufruf: python scripts/36_summary_p1098.py   (nach 34 und 35)
Ergebnis: data/roman_p1098_einordnung.csv, data/roman_p1098_lichtkurven.png
"""
import importlib.util
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("search", Path(__file__).with_name("26_search_car912.py"))
search = importlib.util.module_from_spec(spec)
spec.loader.exec_module(search)
WORK = ROOT / "downloads" / "p1098"

# Nummer (Zeile in roman_p1098_candidates.csv): (Art, Periode in Stunden oder None, Bemerkung)
ECL, ONE, PULS, FLARE = "Bedeckung/Doppelstern", "einmalige Bedeckung", "Pulsation/periodisch", "Flare"
NB, BAD, OPEN = "Signal vom Nachbarstern", "Geraetefehler", "unklar"
CLASSES = {
    104: (ECL, 2.208, "sehr kurze Periode; 40 % tief, flache zweite Bedeckung"),
    0: (ECL, 6.52, "flacher Boden"), 1: (ECL, 3.81, "oder verformter Stern"), 2: (ECL, 7.29, "oder verformter Stern"),
    15: (ECL, 7.57, "Gaia fuehrt ihn als veraenderlich"), 38: (ECL, 21.58, "zwei ungleiche Minima"),
    44: (ECL, 12.08, "oder 24,2 h"), 47: (ECL, None, "Tiefen 4 bis 19 %, Periode offen"), 57: (ECL, 16.76, ""),
    61: (ECL, 10.44, ""), 65: (ECL, 7.08, ""), 67: (ECL, 5.447, ""), 68: (ECL, 13.45, "flach"),
    72: (ECL, 12.04, ""), 77: (ECL, 4.62, "oder 9,2 h"), 85: (ECL, 8.62, "nur 4 % tief, V-Form"),
    100: (ECL, 5.71, "zwei ungleiche Minima"), 131: (ECL, 6.14, "nur 3-5 % tief; oder 12,3 h"),
    153: (ECL, 3.45, "oder 6,9 h"),
    35: (ONE, None, "22 %, flacher Boden, mehrere Stunden"), 46: (ONE, None, "enges Sternpaar, nur Beginn"),
    50: (ONE, None, ""), 53: (ONE, None, "V-Form"), 64: (ONE, None, "nur Ende"), 71: (ONE, None, "nur Ende"),
    75: (ONE, None, ""), 98: (ONE, None, "nur Beginn"), 102: (ONE, None, "3 %, etwa 1 h"),
    115: (ONE, None, "nur Beginn"), 154: (ONE, None, "nur drei Bilder"),
    7: (PULS, 1.032, "10 %, spitze Maxima"), 11: (PULS, 1.045, ""), 21: (PULS, 1.431, ""), 22: (PULS, 2.158, ""),
    13: (PULS, 2.93, "oder 5,9 h"), 24: (PULS, 8.73, "steiler Anstieg, Periode unsicher"),
    25: (PULS, 9.4, ""), 29: (PULS, 3.42, "oder 1,7 h"),
    **{n: (FLARE, None, "") for n in (43, 70, 99, 120, 123, 132, 143, 144, 166, 183, 190, 192, 196, 206)},
    16: (NB, 5.91, "heller Nachbar, Bedeckungsstern"), 55: (NB, 17.24, "Nachbar 0,3 Bogensek., Bedeckungsstern"),
    63: (NB, None, "heller Nachbar, eine Bedeckung"),
    28: (BAD, None, "einzelnes Pixel"), 129: (BAD, None, "einzelnes Pixel"), 155: (BAD, None, "einzelne Pixel"),
    175: (BAD, None, "einzelnes Pixel"),
    80: (OPEN, None, "Anstieg kurz vor einer Luecke"), 106: (OPEN, None, "liegt in einem Beugungsstrahl"),
    173: (OPEN, None, "sehr schwach"), 177: (OPEN, None, "nur wenige Bilder"), 198: (OPEN, None, "ohne Periode"),
}


def refine(t, y, period_h):
    """Periode in +-1 % um den Startwert mit der kleinsten Streuung je Phasenfach."""
    ok = np.isfinite(y)
    tt, v = t[ok], y[ok]
    freqs = np.linspace(0.99, 1.01, 801) * 24 / period_h
    scatter = []
    for f in freqs:
        b = ((tt * f) % 1 * 60).astype(int)
        n, s, q = np.bincount(b, minlength=60), np.bincount(b, v, 60), np.bincount(b, v * v, 60)
        m = n > 1
        scatter.append((q[m] - s[m] ** 2 / n[m]).sum() / (n[m].sum() - m.sum()))
    return 24 / freqs[int(np.argmin(scatter))]


def gaia(position):
    for _ in range(4):
        try:
            table = Catalogs.query_region(position, radius=0.0004, catalog="Gaiadr3")
            break
        except Exception:  # noqa: BLE001
            table = None
    if table is None:
        return {"gaia": "Abfrage fehlgeschlagen"}
    if not len(table):
        return {}
    sep = SkyCoord(table["ra"], table["dec"], unit="deg").separation(position).arcsec
    k = int(np.argmin(sep))
    return {"gaia": str(table["source_id"][k]), "gaia_abstand": round(float(sep[k]), 2),
            "g_mag": round(float(table["phot_g_mean_mag"][k]), 2), "gaia_variabel": str(table["phot_variable_flag"][k])}


def main() -> None:
    warnings.filterwarnings("ignore")
    cand = pd.read_csv(ROOT / "data" / "roman_p1098_candidates.csv")
    cache, curves, rows = {}, {}, []
    for number, (kind, period, note) in CLASSES.items():
        q = cand.iloc[number]
        if q.det not in cache:
            d = np.load(WORK / f"b1_{q.det}.npz")
            cache[q.det] = (d["mjd"], search.relative_flux(d)[0])
        mjd, r = cache[q.det]
        y = r[:, int(q.star)] / np.nanmedian(r[:, int(q.star)])
        t = mjd - mjd[0]
        if period and kind in (ECL, PULS):
            period = refine(t, y, period)
        curves[number] = (t * 24, y, period)
        jy = q.flux * 0.55553 * 2.641e-13 * 1e6 * 1.28  # 3-px-Blende, auf die ganze Lichtmenge hochgerechnet
        row = {"nr": number, "art": kind, "ra": round(q.ra, 6), "dec": round(q.dec, 6), "det": q.det,
               "mag_f129": round(8.9 - 2.5 * np.log10(jy), 1), "periode_h": round(period, 4) if period else None,
               "tiefstes_pct": round(100 * (np.nanquantile(y, 0.01) - 1), 1),
               "hoechstes_pct": round(100 * (np.nanmax(y) - 1), 1), "bemerkung": note}
        row.update(gaia(SkyCoord(q.ra * u.deg, q.dec * u.deg)))
        rows.append(row)
    table = pd.DataFrame(rows).sort_values(["art", "nr"])
    table.to_csv(ROOT / "data" / "roman_p1098_einordnung.csv", index=False)
    print(table.art.value_counts().to_string())
    print("von Gaia als veraenderlich gefuehrt:", list(table.nr[table.get("gaia_variabel") == "VARIABLE"]))

    show = [(104, "Sehr enges Paar"), (0, "Bedeckung, flacher Boden"), (100, "Bedeckung, zwei Minima"),
            (44, "Tiefe Bedeckung"), (131, "Flache Bedeckung (3-5 %)"), (35, "Lange Bedeckung (einmal)"),
            (7, "Pulsationsstern"), (24, "Veraenderlich"), (43, "Flare"), (70, "Flare, sehr schwacher Stern")]
    fig, axes = plt.subplots(5, 2, figsize=(9, 13))
    for ax, (number, title) in zip(axes.ravel(), show):
        t, y, period = curves[number]
        if period and CLASSES[number][0] in (ECL, PULS) and number != 24:
            phase = (t / period) % 1
            ax.plot(np.r_[phase, phase + 1], np.r_[y, y], "k.", ms=2.5)
            ax.set_xlabel("Phase", fontsize=8)
            title += f", P = {period:.2f} h".replace(".", ",")
        else:
            ax.plot(t, y, "k.", ms=2.5)
            ax.set_xlabel("Stunden seit 18.12.2026, 10:20 UT", fontsize=8)
        ax.set_title(f"Nr. {number}: {title}", fontsize=9)
        ax.tick_params(labelsize=7)
    fig.suptitle("Roman, Programm 1098 (F129, Carina): Helligkeit relativ zum Mittel", fontsize=11)
    plt.tight_layout()
    plt.savefig(ROOT / "data" / "roman_p1098_lichtkurven.png", dpi=150)


if __name__ == "__main__":
    main()
