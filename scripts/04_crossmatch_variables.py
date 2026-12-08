#!/usr/bin/env python3
"""Gleicht das CAR 166 LMC-Feld (alle 18 WFI-Detektoren) mit bekannten
Katalogen veraenderlicher Sterne ab (MACHO, EROS-2).

Zweck: ein Sanity-Check, BEVOR man nach neuen Kandidaten sucht -- zeigt,
ob und wo im Feld bereits bekannte veraenderliche Sterne liegen. Das
liefert (a) eine Erwartung, was eine eigene Suche ueberhaupt finden
koennte, und (b) spaeter eine Moeglichkeit, eigene Photometrie an
bekannten Objekten zu validieren, statt nur unbekannte "Kandidaten" zu
posten.

Wichtig: CDS/VizieR in Strassburg (vizier.cds.unistra.fr) hatte am
8.12.2026 einen Sicherheitsvorfall und war nicht erreichbar. Dieses
Skript schreibt daher vor dem Import von astroquery.vizier den
Harvard-Mirror (vizier.cfa.harvard.edu) in die lokale astroquery.cfg --
astroquery.vizier.conf.server laesst sich nach dem Import nicht mehr
zur Laufzeit aendern (bekannte astroquery-Einschraenkung).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import astropy.config  # noqa: E402

_cfg_file = Path(astropy.config.get_config_dir()) / "astroquery.cfg"
_cfg_file.parent.mkdir(parents=True, exist_ok=True)
_cfg_text = _cfg_file.read_text() if _cfg_file.exists() else ""
if "[vizier]" not in _cfg_text:
    with open(_cfg_file, "a") as _f:
        _f.write("\n[vizier]\nserver = vizier.cfa.harvard.edu\n")

import astropy.units as u  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.coordinates import SkyCoord  # noqa: E402
from astropy.table import vstack  # noqa: E402
from astroquery.vizier import Vizier  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CATALOG_CSV = ROOT / "data" / "roman_public_bulge_timedomain_observations.csv"
OUT_CSV = ROOT / "data" / "car166_known_variables.csv"

FIELD_OBS_TITLE = "CAR 166: Crowded Field Time Series"
DETECTOR_RADIUS = 4.5 * u.arcmin  # knapp innerhalb eines einzelnen WFI-Detektors (FOV ~7.5' Seitenlaenge)

# Gut besetzte, oeffentlich zugaengliche Variable-Star-Kataloge der LMC
# (klassische Surveys MACHO/EROS-2; OGLE-Kataloge sind ueber find_catalogs()
# auf diesem Mirror momentan nicht sauber auffindbar -- siehe README).
CATALOGS = {
    "II/247": ("MACHO LMC Variables (allgemein)", "RAJ2000", "DEJ2000"),
    "J/A+A/566/A43": ("EROS-2 LMC periodische Variable (EPOCH)", "RAJ2000", "DEJ2000"),
    "J/ApJ/663/249": ("MACHO LMC Bedeckungsveraenderliche", "RAJ2000", "DEJ2000"),
    "J/ApJ/598/597": ("MACHO LMC RR-Lyrae (Grundmode)", "RAJ2000", "DEJ2000"),
    "J/ApJ/542/257": ("MACHO LMC RR-Lyrae (1. Oberton)", "RAJ2000", "DEJ2000"),
}


def detector_centers() -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    centers = sub.groupby("detector")[["s_ra", "s_dec"]].median()
    return centers.reset_index()


def main() -> None:
    centers = detector_centers()
    print(f"{len(centers)} Detektoren im Feld {FIELD_OBS_TITLE!r}.")

    v = Vizier(columns=["*"], row_limit=-1)
    print(f"VizieR-Server: {v.VIZIER_SERVER}")

    all_hits = []
    for _, row in centers.iterrows():
        detector = row["detector"]
        coord = SkyCoord(ra=row["s_ra"], dec=row["s_dec"], unit="deg")
        for cat_id, (desc, ra_col, dec_col) in CATALOGS.items():
            try:
                result = v.query_region(coord, radius=DETECTOR_RADIUS, catalog=cat_id)
            except Exception as exc:  # noqa: BLE001
                print(f"  {detector} {cat_id}: FEHLER {exc}")
                continue
            if len(result) == 0 or len(result[0]) == 0:
                continue
            table = result[0]
            n = len(table)
            print(f"  {detector} {cat_id} ({desc}): {n} Treffer")
            hit_coords = SkyCoord(ra=table[ra_col], dec=table[dec_col], unit="deg")
            for i in range(n):
                all_hits.append(
                    {
                        "detector": detector,
                        "catalog": cat_id,
                        "catalog_desc": desc,
                        "ra": hit_coords.ra.deg[i],
                        "dec": hit_coords.dec.deg[i],
                        "sep_arcsec_from_center": coord.separation(hit_coords[i]).arcsec,
                    }
                )

    if not all_hits:
        print("\nKeine bekannten veraenderlichen Sterne in einem der 18 Detektor-Footprints gefunden.")
        return

    hits_df = pd.DataFrame(all_hits)
    hits_df.to_csv(OUT_CSV, index=False)
    print(f"\n{len(hits_df)} bekannte veraenderliche Sterne im CAR-166-Mosaik gefunden "
          f"(ueber alle Kataloge/Detektoren, Duplikate zwischen Katalogen moeglich).")
    print(hits_df.groupby(["detector", "catalog"]).size())
    print(f"\nGespeichert unter {OUT_CSV}")


if __name__ == "__main__":
    main()
