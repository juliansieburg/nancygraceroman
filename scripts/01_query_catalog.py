#!/usr/bin/env python3
"""Fragt oeffentliche Roman-WFI-Beobachtungen in MAST ab und speichert sie als CSV.

Beispiel:
    python scripts/01_query_catalog.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from roman_mast.query import query_roman_observations, save_catalog_csv  # noqa: E402

DATA_DIR = Path(__file__).resolve().parents[1] / "data"


def main() -> None:
    print("Frage alle oeffentlichen Roman-WFI-Beobachtungen in MAST ab ...")
    all_public = query_roman_observations(public_only=True)
    print(f"  -> {len(all_public)} oeffentliche Beobachtungen gefunden.")
    all_csv = save_catalog_csv(all_public, DATA_DIR / "roman_public_observations_full.csv")
    print(f"  -> gespeichert unter {all_csv}")

    print()
    print("Filtere auf Beobachtungen mit Bezug zu Crowded-Field-/Bulge-Zeitreihen "
          "(relevant fuer Microlensing-Exoplaneten und veraenderliche Objekte) ...")
    bulge_keywords = ["crowded field", "gbtds", "bulge"]
    tables = []
    for kw in bulge_keywords:
        t = query_roman_observations(public_only=True, obs_title_contains=kw)
        print(f"  Suchbegriff '{kw}': {len(t)} Treffer")
        tables.append(t)

    from astropy.table import unique, vstack

    combined = unique(vstack(tables), keys="obsid") if tables else tables[0]
    print(f"  -> zusammen {len(combined)} eindeutige Beobachtungen.")

    bulge_csv = save_catalog_csv(
        combined, DATA_DIR / "roman_public_bulge_timedomain_observations.csv"
    )
    print(f"  -> gespeichert unter {bulge_csv}")


if __name__ == "__main__":
    main()
