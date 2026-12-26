#!/usr/bin/env python3
"""Zusammenfassung ueber alle durchsuchten Detektoren: bekannte Kleinkoerper
(durchgezogen / wiedergefunden), unbekannte Objekte je Geschwindigkeitsklasse
und Nachweis je Filter (SNR >= 5 aus der Nachmessung)."""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.path import Path as Polygon
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parents[1]
DATA, WORK = ROOT / "data", ROOT / "downloads" / "p1083"
EPH_MJD = 61313.92222222222  # Zeitpunkt der JPL-Abfrage in Skript 14


def known_on_detector(det: str, known: pd.DataFrame) -> list[str]:
    """Bekannte Koerper, die in mindestens 12 Bildern auf dem Detektor lagen."""
    cats = sorted(WORK.glob(f"r0108301*_{det}_*.csv"))
    if not cats or known.empty:
        return []
    first = pd.read_csv(cats[0], usecols=["ra", "dec"])
    pts = first.to_numpy()
    poly = Polygon(pts[ConvexHull(pts).vertices])
    mjd = np.array([pd.read_csv(c, usecols=["mjd"], nrows=1).mjd.iloc[0] for c in cats])
    hours = (mjd - EPH_MJD) * 24
    names = []
    for _, k in known.iterrows():
        h, m, s = map(float, str(k["Astrometric RA (hh:mm:ss)"]).split(":"))
        d = str(k["Astrometric Dec (dd mm'ss\")"]).replace("'", " ").replace('"', " ").split()
        ra = (h + m / 60 + s / 3600) * 15
        dec = (-1 if d[0].startswith("-") else 1) * (abs(float(d[0])) + float(d[1]) / 60 + float(d[2]) / 3600)
        path = np.c_[ra + k['RA rate ("/h)'] * hours / 3600 / np.cos(np.radians(dec)), dec + k['Dec rate ("/h)'] * hours / 3600]
        if poly.contains_points(path).sum() >= 12:
            names.append(str(k["Object name"]).strip())
    return names


def main() -> None:
    rows, unknown = [], []
    for path in sorted(DATA.glob("roman_p1083_forced_wfi??.csv")):
        det = path.stem[-5:]
        cross = pd.read_csv(DATA / f"roman_p1083_crossmatch_{det}.csv")
        forced = pd.read_csv(path).set_index("object")
        known = pd.read_csv(DATA / f"roman_p1083_known_in_field_{det}.csv")
        crossed = known_on_detector(det, known)
        found = [str(n).strip() for n in cross.known_name.dropna()]
        rows.append({"detektor": det, "objekte": len(cross), "bekannt_auf_detektor": len(crossed),
                     "davon_gefunden": len(set(crossed) & set(found)), "bekannt_gesamt": len(set(found)),
                     "nicht_gefunden": "; ".join(sorted(set(crossed) - set(found)))})
        for _, o in cross[cross.known_name.isna()].iterrows():
            f = forced.loc[o.object]
            good = int(f.snr_F106 >= 5) + int(f.snr_F158 >= 5)
            testable = int(f.n_F106 >= 8) + int(f.n_F158 >= 8)
            unknown.append({"detektor": det, "object": int(o.object), "speed": o.speed_arcsec_per_hour, "pa": o.pa_deg,
                            "ra": o.ra_mid, "dec": o.dec_mid, "mjd": o.mjd_mid, "n": o.n, "filters": o.filters,
                            "stack_snr": o.stack_snr, "snr_F106": f.snr_F106, "snr_F158": f.snr_F158,
                            "filter_ok": good, "filter_pruefbar": testable})
    table, unk = pd.DataFrame(rows), pd.DataFrame(unknown)
    table.to_csv(DATA / "roman_p1083_summary.csv", index=False)
    unk.to_csv(DATA / "roman_p1083_unknown_all.csv", index=False)
    print(table.to_string(index=False))
    print("\nSumme:", table.drop(columns=["detektor", "nicht_gefunden"]).sum().to_dict())
    print(f"\nUnbekannt: {len(unk)}; in beiden Filtern {int((unk.filter_ok == 2).sum())}, "
          f"in einem {int((unk.filter_ok == 1).sum())}, in keinem {int((unk.filter_ok == 0).sum())}")
    slow = unk[unk.speed < 4].sort_values(["speed"])
    print("\nLangsame (< 4 Bogensek./h):")
    print(slow[["detektor", "object", "speed", "pa", "ra", "dec", "n", "stack_snr", "snr_F106", "snr_F158"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
