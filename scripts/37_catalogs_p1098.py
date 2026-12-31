#!/usr/bin/env python3
"""Neuheitspruefung der 48-h-Zeitserie gegen VSX (AAVSO) und die
Veraenderlichen-Tabellen von Gaia DR3 (ESA-Archiv), ohne VizieR.

Aufruf: python scripts/37_catalogs_p1098.py   (nach 36)
Ergaenzt data/roman_p1098_einordnung.csv um die Spalten vsx_* und gaia_klasse
und schreibt data/roman_p1098_helle.csv (uebersteuerte Sterne).
"""
import io
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "downloads" / "p1098"
RA, DEC, RADIUS = 136.19, -70.17, 0.8  # Grad; deckt alle 18 Detektoren ab
# Uebersteuerte Sterne, sichtbar nur ueber ihre Strahlen: (RA, Dek, eigene Periode in h)
BRIGHT = {"wfi18": (136.11966, -70.54182, "9,06"), "wfi02": (136.19453, -70.14578, "einmal ~10 h schwaecher"),
          "wfi04": (136.51534, -69.88351, "6,96"), "wfi01": (None, None, "7,86")}
ADQL = f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, c.best_class_name, e.frequency AS ecl_frequency
FROM gaiadr3.gaia_source AS g JOIN gaiadr3.vari_summary AS v ON v.source_id = g.source_id
LEFT JOIN gaiadr3.vari_classifier_result AS c ON c.source_id = g.source_id
LEFT JOIN gaiadr3.vari_eclipsing_binary AS e ON e.source_id = g.source_id
WHERE 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {RA}, {DEC}, {RADIUS}))"""


def cached(name: str, url: str, data: dict | None = None) -> str:
    path = WORK / name
    if not path.exists():
        body = urllib.parse.urlencode(data).encode() if data else None
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, body, timeout=200) as response:
                    path.write_bytes(response.read())
                break
            except Exception:  # noqa: BLE001
                if attempt == 3:
                    raise
                time.sleep(30)
    return path.read_text()


def coords(table: pd.DataFrame) -> SkyCoord:
    return SkyCoord(table.ra.to_numpy() * u.deg, table.dec.to_numpy() * u.deg)


def main() -> None:
    query = urllib.parse.urlencode({"view": "api.list", "ra": RA, "dec": DEC, "radius": RADIUS, "format": "json"})
    vsx = pd.DataFrame(json.loads(cached("vsx.json", f"https://vsx.aavso.org/index.php?{query}"))["VSXObjects"]["VSXObject"])
    vsx["ra"], vsx["dec"] = vsx.RA2000.astype(float), vsx.Declination2000.astype(float)
    gaia = pd.read_csv(io.StringIO(cached("gaia_vari.csv", "https://gea.esac.esa.int/tap-server/tap/sync",
                                          {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": ADQL})))
    gaia = gaia.drop_duplicates("source_id").reset_index(drop=True)
    print(f"VSX: {len(vsx)} Eintraege, Gaia DR3 veraenderlich: {len(gaia)}")

    def match(table: pd.DataFrame) -> pd.DataFrame:
        out = table.copy()
        i, sep, _ = coords(out).match_to_catalog_sky(coords(vsx))
        near = sep.arcsec < 5
        out["vsx_name"] = np.where(near, vsx.Name.to_numpy()[i], None)
        out["vsx_typ"] = np.where(near, vsx.VariabilityType.to_numpy()[i], None)
        out["vsx_periode_h"] = np.where(near, np.round(pd.to_numeric(vsx.Period, errors="coerce").to_numpy()[i] * 24, 3), np.nan)
        i, sep, _ = coords(out).match_to_catalog_sky(coords(gaia))
        out["gaia_klasse"] = np.where(sep.arcsec < 2.5, gaia.best_class_name.to_numpy()[i], None)
        return out

    path = ROOT / "data" / "roman_p1098_einordnung.csv"
    table = match(pd.read_csv(path))
    table.to_csv(path, index=False)
    cand = pd.read_csv(ROOT / "data" / "roman_p1098_candidates.csv")
    bright = pd.DataFrame([{"det": det, "ra": cand.ra[23] if ra is None else ra, "dec": cand.dec[23] if ra is None else dec,
                            "eigene_periode_h": p} for det, (ra, dec, p) in BRIGHT.items()])
    bright = match(bright)
    bright.to_csv(ROOT / "data" / "roman_p1098_helle.csv", index=False)
    print(bright.to_string(index=False))
    real = table[table.art.isin(["Bedeckung/Doppelstern", "Flare", "einmalige Bedeckung", "Pulsation/periodisch"])]
    known = real.vsx_name.notna() | real.gaia_klasse.notna()
    print(f"Bestaetigte Quellen: {len(real)}, davon katalogisiert: {int(known.sum())} {list(real.nr[known])}")
    nb = table[table.art == "Signal vom Nachbarstern"]
    print("Nachbarsignale katalogisiert:", list(nb.nr[nb.vsx_name.notna() | nb.gaia_klasse.notna()]))


if __name__ == "__main__":
    main()
