"""Abfrage oeffentlicher Nancy Grace Roman Space Telescope (WFI) Beobachtungen in MAST.

Nutzt die klassische CAOM-Suche von astroquery.mast.Observations mit
obs_collection="ROMAN". Dieser Weg benoetigt keinen MAST-Account und keinen
API-Key -- die Metadaten-Suche ist fuer die oeffentlichen Roman-Daten frei
zugaenglich.
"""
from __future__ import annotations

from pathlib import Path

from astropy.table import Table
from astroquery.mast import Observations

OBS_COLLECTION = "ROMAN"

# Spalten, die fuer einen Ueberblick ueber eine Beobachtung am wichtigsten sind.
SUMMARY_COLUMNS = [
    "obs_id",
    "target_name",
    "obs_title",
    "proposal_id",
    "proposal_type",
    "instrument_name",
    "filters",
    "dataproduct_type",
    "calib_level",
    "t_min",
    "t_max",
    "t_exptime",
    "s_ra",
    "s_dec",
    "dataRights",
]


def query_roman_observations(
    *,
    public_only: bool = True,
    filters: str | list[str] | None = None,
    obs_title_contains: str | None = None,
    calib_level: int | list[int] | None = None,
    coordinates: str | None = None,
    radius: str = "10 arcmin",
    **extra_criteria,
) -> Table:
    """Fragt oeffentliche Roman-WFI-Beobachtungen in MAST ab.

    Parameters
    ----------
    public_only:
        Nur Beobachtungen mit dataRights == "PUBLIC" (Standard: True).
    filters:
        Ein oder mehrere WFI-Filter/Optical Elements, z.B. "F146" oder
        ["F146", "F158"].
    obs_title_contains:
        Falls gesetzt, werden nach der Abfrage nur Zeilen behalten, deren
        obs_title diesen Teilstring enthaelt (z.B. "Crowded Field" oder
        "GBTDS"). Client-seitiger Filter, da die MAST-API kein "contains"
        fuer obs_title anbietet.
    calib_level:
        Datenlevel(s), z.B. 2 fuer kalibrierte Rate-Images.
    coordinates:
        Optionale Koordinaten ("RA DEC" in Grad) fuer eine Umgebungssuche.
    radius:
        Suchradius bei Koordinatenabfrage (Standard 10 arcmin, MAST-Limit 30 arcmin).
    **extra_criteria:
        Weitere Kriterien, die direkt an Observations.query_criteria
        durchgereicht werden (z.B. proposal_id=1009).

    Returns
    -------
    astropy.table.Table mit den Treffern.
    """
    criteria = dict(obs_collection=OBS_COLLECTION)
    if public_only:
        criteria["dataRights"] = "PUBLIC"
    if filters is not None:
        criteria["filters"] = filters
    if calib_level is not None:
        criteria["calib_level"] = calib_level
    if coordinates is not None:
        criteria["coordinates"] = coordinates
        criteria["radius"] = radius
    criteria.update(extra_criteria)

    table = Observations.query_criteria(**criteria)

    if obs_title_contains:
        needle = obs_title_contains.lower()
        mask = [
            (row is not None) and (needle in str(row).lower())
            for row in table["obs_title"]
        ]
        table = table[mask]

    return table


def save_catalog_csv(table: Table, path: str | Path, columns: list[str] | None = None) -> Path:
    """Speichert eine Beobachtungstabelle als CSV-Datei.

    Parameters
    ----------
    table:
        Ergebnis von query_roman_observations.
    path:
        Zielpfad der CSV-Datei.
    columns:
        Falls gesetzt, werden nur diese Spalten gespeichert (Standard:
        SUMMARY_COLUMNS, soweit vorhanden).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if columns is None:
        columns = [c for c in SUMMARY_COLUMNS if c in table.colnames]

    table[columns].write(path, format="ascii.csv", overwrite=True)
    return path
