#!/usr/bin/env python3
"""Treffer der 48-h-Suche sortieren, Nachbarn zusammenfassen, Kataloge
abgleichen (nach 33_search_p1098.py).

Kataloge aus VizieR (Zwischenspeicher downloads/p1098/cat_*.csv).
Ergebnis: data/roman_p1098_candidates.csv
"""
import importlib.util
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("car", Path(__file__).with_name("27_candidates_car912.py"))
car = importlib.util.module_from_spec(spec)
spec.loader.exec_module(car)
WORK = ROOT / "downloads" / "p1098"
CENTER = SkyCoord(136.19 * u.deg, -70.17 * u.deg)
POWER, DIP, UP = 0.2, 10.0, 10.0  # oberhalb von 99,9 % der Lichtkurven in dip und up
CATALOGS = (("VSX", "B/vsx/vsx", "Type", "Name"), ("Gaia-Veraenderliche", "I/358/vclassre", "Class", "Source"),
            ("Gaia-Bedeckung", "I/358/veb", None, "Source"), ("ASAS-SN", "II/366/catalog", "Type", "ASASSN-V"))


def catalogs() -> tuple[pd.DataFrame, list]:
    out, failed = [], []
    finder = Vizier(columns=["_RAJ2000", "_DEJ2000", "**"], row_limit=-1, timeout=200)
    for name, cat, kind, label in CATALOGS:
        path = WORK / f"cat_{cat.replace('/', '_')}.csv"
        for attempt in range(4):
            if path.exists():
                break
            try:
                found = finder.query_region(CENTER, radius=1.0 * u.deg, catalog=cat)
                (found[0].to_pandas() if len(found) else pd.DataFrame()).to_csv(path, index=False)
            except Exception as exc:  # noqa: BLE001
                print(f"{name}: {type(exc).__name__}", flush=True)
                time.sleep(15)
        if not path.exists():
            failed.append(name)
            continue
        try:
            c = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            c = pd.DataFrame()
        print(f"{name}: {len(c)} Eintraege im Umkreis von 1 Grad")
        if not len(c):
            continue
        ra = next(k for k in ("_RAJ2000", "RA_ICRS", "RAJ2000") if k in c)
        dec = next(k for k in ("_DEJ2000", "DE_ICRS", "DEJ2000") if k in c)
        out.append(pd.DataFrame({"catalog": name, "name": c[label].astype(str) if label in c else "",
                                 "type": c[kind] if kind in c else "ECL", "ra": c[ra], "dec": c[dec],
                                 "period_d": c.get("Period", c.get("Per", np.nan))}))
    empty = pd.DataFrame(columns=["catalog", "name", "type", "ra", "dec", "period_d"])
    return (pd.concat(out, ignore_index=True) if out else empty), failed


def main() -> None:
    s = pd.read_csv(WORK / "stats.csv")
    s = s[(s.badfrac < 0.05) & s.x.between(12, 4075) & s.y.between(12, 4075)].reset_index(drop=True)
    print(f"{len(s)} Lichtkurven | dip>{DIP:g}: {(s.dip > DIP).sum()} | Gegenprobe up>{UP:g}: {(s.up > UP).sum()} "
          f"| power>{POWER:g}: {(s.power > POWER).sum()}")
    hit = s[(s.power > POWER) | (s.dip > DIP) | (s.up > UP)].copy().reset_index(drop=True)
    hit["period_h"] = 24 / hit.freq
    hit["score"] = np.maximum.reduce([hit.power / POWER, hit.dip / DIP, hit.up / UP])
    hit["change"] = hit.flux * hit.sigma
    hit["source"] = car.groups(hit, 1.5)
    hit["n_rows"] = hit.groupby("source").source.transform("size")
    best = hit.sort_values(["source", "change"], ascending=[True, False]).drop_duplicates("source").copy()
    cat, failed = catalogs()
    for column in ("catalog", "name", "type", "period_d"):
        best[column] = None
    if len(cat):
        i, sep, _ = car.sky(best).match_to_catalog_sky(car.sky(cat))
        near = sep.arcsec < 1.5
        for column in ("catalog", "name", "type", "period_d"):
            best[column] = np.where(near, cat[column].to_numpy()[i], None)
    best = best.sort_values("score", ascending=False)
    keep = ["det", "star", "ra", "dec", "x", "y", "flux", "sigma", "typical", "power", "period_h", "dip", "depth",
            "dip_start", "dip_len", "up", "up_start", "up_len", "score", "n_rows", "catalog", "name", "type", "period_d"]
    best[keep].to_csv(ROOT / "data" / "roman_p1098_candidates.csv", index=False, float_format="%.7g")
    print(f"{len(best)} Quellen, davon {int(best.catalog.notna().sum())} in Katalogen | nicht abrufbar: {failed or 'keine'}")
    if len(cat):
        stars = pd.read_csv(WORK / "stats.csv", usecols=["ra", "dec"])
        _, sep, _ = car.sky(cat).match_to_catalog_sky(car.sky(stars))
        print("Katalogeintraege mit vermessenem Stern:", int((sep.arcsec < 0.5).sum()))


if __name__ == "__main__":
    main()
