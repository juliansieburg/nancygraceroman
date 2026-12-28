#!/usr/bin/env python3
"""Treffer der CAR-912-Suche sortieren, Nachbarn zusammenfassen, Kataloge
abgleichen (nach 26_search_car912.py).

Die Kataloge (VSX und Gaia-DR3-Veraenderliche aus VizieR) liegen als CSV in
downloads/car912/. Ergebnis: data/roman_car912_candidates.csv und
data/roman_car912_known.csv.
"""
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
from astroquery.vizier import Vizier

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "car912"
# Schwellen weit oberhalb des Rauschens (99,9 %: power 0,08, dip und up 6)
POWER, DIP, UP = 0.15, 9.0, 9.0


def catalogs() -> pd.DataFrame:
    out = []
    for name, cat, ra, dec, kind in (("vsx", "B/vsx/vsx", "RAJ2000", "DEJ2000", "Type"),
                                     ("gaiavar", "I/358/vclassre", "RA_ICRS", "DE_ICRS", "Class")):
        path = WORK / f"cat_{name}.csv"
        if not path.exists():
            table = Vizier(columns=["**"], row_limit=-1, timeout=200).query_region(
                SkyCoord(250.48 * u.deg, 36.50 * u.deg), radius=1.0 * u.deg, catalog=cat)[0]
            table.to_pandas().to_csv(path, index=False)
        c = pd.read_csv(path)
        label = c["Name"] if "Name" in c else "Gaia DR3 " + c["Source"].astype(str)
        out.append(pd.DataFrame({"catalog": name, "name": label, "type": c[kind], "ra": c[ra], "dec": c[dec],
                                 "period_d": c.get("Period", np.nan)}))
    return pd.concat(out, ignore_index=True)


def sky(table) -> SkyCoord:
    return SkyCoord(table.ra.to_numpy() * u.deg, table.dec.to_numpy() * u.deg)


def groups(table: pd.DataFrame, radius: float) -> np.ndarray:
    """Nummer je Gruppe von Treffern, die naeher als radius (Bogensekunden) liegen."""
    parent = np.arange(len(table))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    coords = sky(table)
    i, j, _, _ = search_around_sky(coords, coords, radius * u.arcsec)
    for a, b in zip(i, j):
        parent[find(a)] = find(b)
    return np.array([find(k) for k in range(len(table))])


def main() -> None:
    s = pd.read_csv(WORK / "stats.csv")
    s = s[(s.badfrac < 0.05) & s.x.between(12, 4075) & s.y.between(12, 4075)].reset_index(drop=True)
    print(f"{len(s)} Lichtkurven | dip>{DIP:g}: {(s.dip > DIP).sum()} | Gegenprobe up>{UP:g}: {(s.up > UP).sum()} "
          f"| power>{POWER:g}: {(s.power > POWER).sum()}")
    hit = s[(s.power > POWER) | (s.dip > DIP) | (s.up > UP)].copy().reset_index(drop=True)
    hit["period_h"] = 24 / hit.freq
    hit["score"] = np.maximum.reduce([hit.power / POWER, hit.dip / DIP, hit.up / UP])
    # Nachbarn (auch zwischen den Bloecken) sind dieselbe Quelle: staerkste Aenderung behalten
    hit["change"] = hit.flux * hit.sigma
    hit["source"] = groups(hit, 1.5)
    hit["n_rows"] = hit.groupby("source").source.transform("size")
    hit["n_blocks"] = hit.groupby("source").block.transform("nunique")
    best = hit.sort_values(["source", "change"], ascending=[True, False]).drop_duplicates("source")

    cat = catalogs()
    i, sep, _ = sky(best).match_to_catalog_sky(sky(cat))
    near = sep.arcsec < 1.5
    for column in ("catalog", "name", "type", "period_d"):
        best[column] = np.where(near, cat[column].to_numpy()[i], None)
    best = best.sort_values("score", ascending=False)
    (ROOT / "data").mkdir(exist_ok=True)
    keep = ["block", "det", "star", "ra", "dec", "x", "y", "flux", "sigma", "typical", "power", "period_h", "dip",
            "depth", "dip_start", "dip_len", "outside", "up", "up_start", "up_len", "score", "n_rows", "n_blocks",
            "catalog", "name", "type", "period_d"]
    # Einordnung nach Sichtpruefung aller Kurven (von Hand gepflegt)
    classes = ROOT / "data" / "roman_car912_einordnung.csv"
    if classes.exists():
        best = best.merge(pd.read_csv(classes), on=["block", "det", "star"], how="left")
        keep = keep + ["klasse", "hinweis", "gegenprobe"]
    best[keep].to_csv(ROOT / "data" / "roman_car912_candidates.csv", index=False, float_format="%.7g")
    print(f"{len(best)} Quellen, davon {int(near.sum())} in VSX/Gaia bekannt")

    # Gegenprobe: welche bekannten Veraenderlichen sind vermessen, und wurden sie gefunden?
    stars = pd.read_csv(WORK / "stats.csv")
    i, sep, _ = sky(cat).match_to_catalog_sky(sky(stars))
    known = cat.assign(sep=sep.arcsec)
    for column in ("block", "det", "star", "flux", "sigma", "typical", "power", "freq", "dip", "up", "badfrac"):
        known[column] = stars[column].to_numpy()[i]
    known = known[known.sep < 0.5].copy()
    known["found"] = (known.power > POWER) | (known.dip > DIP) | (known.up > UP)
    known.to_csv(ROOT / "data" / "roman_car912_known.csv", index=False, float_format="%.7g")
    print(f"bekannte Eintraege mit vermessenem Stern: {len(known)}, davon gefunden: {int(known.found.sum())}")


if __name__ == "__main__":
    main()
