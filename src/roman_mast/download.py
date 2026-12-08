"""Download einzelner, kleiner Roman-WFI-Datenprodukte aus MAST.

Wichtiger Hinweis (Stand 2026-12-08, Tag der oeffentlichen Freigabe der
Roman-Daten): Das Auflisten oeffentlicher Roman-Beobachtungen
(astroquery.mast.Observations.query_criteria) funktioniert komplett ohne
Account/Token. Der tatsaechliche Datei-Download ist fuer die Mission
"ROMAN" aktuell jedoch blockiert:

* Der klassische Download-Weg (Observations.download_products /
  Observations.download_file) liefert fuer ROMAN-Produkte einen
  "400 Bad Request" von mast.stsci.edu -- die Mission ist in diesem
  aelteren Download-Gateway offenbar noch nicht hinterlegt.
* Der neue, Roman-spezifische Such- und Download-Dienst
  (astroquery.mast.MastMissions(mission="roman")) verlangt fuer JEDEN
  Aufruf -- auch nur das Auflisten von Produkten oder den Download oeffentlicher
  Dateien -- eine Authentifizierung ("Only authorized users can make
  retrieve product API call"), obwohl die MAST-Dokumentation oeffentliche
  Daten als frei abrufbar beschreibt.
* Der oeffentliche S3-Bucket "stpubdata" (s3://stpubdata/roman/) enthaelt
  bislang nur "crds/" (Kalibrationsreferenzdateien) und "nexus/"
  (Research-Nexus-Umgebung), aber keine Wissenschaftsdaten-Produkte.

Dieses Modul ist deshalb so geschrieben, dass es den Download ueber den
klassischen Weg versucht und bei einem Fehlschlag eine klare, verstaendliche
Fehlermeldung ausgibt statt stillschweigend zu scheitern. Sobald MAST den
Zugriff freischaltet (oder ein kostenloser MAST-API-Token verwendet wird),
sollte dieselbe Funktion ohne Code-Aenderung funktionieren.
"""
from __future__ import annotations

from pathlib import Path

from astropy.table import Row, Table
from astroquery.mast import Observations

MAX_TOTAL_BYTES = 2 * 1024**3  # 2 GB Budget-Obergrenze fuer diese Pipeline


class RomanDownloadBlocked(RuntimeError):
    """Wird ausgeloest, wenn MAST den Download eines Roman-Produkts verweigert."""


def get_products(observation_row: Row) -> Table:
    """Liefert die Liste der Datenprodukte zu einer einzelnen Beobachtungszeile."""
    return Observations.get_product_list(observation_row)


def pick_small_product(products: Table, *, prefer_subgroup: str = "CAL", max_bytes: int | None = None) -> Row:
    """Waehlt ein einzelnes, moeglichst kleines Produkt aus einer Produktliste.

    Parameters
    ----------
    products:
        Ergebnis von get_products().
    prefer_subgroup:
        Bevorzugte productSubGroupDescription, z.B. "CAL" (Level-2-Bild) oder
        "WCS" (sehr kleine Zusatzdatei, einige zehn KB).
    max_bytes:
        Falls gesetzt, kommen nur Produkte unterhalb dieser Groesse in Frage.
    """
    candidates = products
    if max_bytes is not None:
        candidates = candidates[candidates["size"] < max_bytes]
    if len(candidates) == 0:
        raise ValueError("Kein Produkt passt in das gegebene Groessenlimit.")

    preferred = candidates[candidates["productSubGroupDescription"] == prefer_subgroup]
    pool = preferred if len(preferred) > 0 else candidates

    sizes = list(pool["size"])
    smallest_idx = sizes.index(min(sizes))
    return pool[smallest_idx]


def download_product(product_row: Row, download_dir: str | Path) -> Path:
    """Laedt ein einzelnes Datenprodukt herunter und prueft dabei das 2-GB-Budget.

    Raises
    ------
    RomanDownloadBlocked
        Wenn MAST den Download verweigert (siehe Modul-Docstring).
    """
    download_dir = Path(download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)

    size = int(product_row["size"])
    if size > MAX_TOTAL_BYTES:
        raise ValueError(
            f"Produkt ist mit {size / 1e9:.2f} GB zu gross fuer das 2-GB-Budget dieser Pipeline."
        )

    manifest = Observations.download_products(Table(product_row), download_dir=str(download_dir))
    row = manifest[0]
    status = str(row["Status"])
    if status != "COMPLETE":
        raise RomanDownloadBlocked(
            "MAST hat den Download verweigert "
            f"(Status={status}, Message={row['Message']!r}).\n"
            "Hintergrund: siehe Docstring von roman_mast.download -- die "
            "Roman-Mission benoetigt aktuell entweder ein Update auf "
            "MAST-Seite oder einen authentifizierten Zugriff ueber "
            "astroquery.mast.MastMissions mit einem kostenlosen MAST-Token."
        )

    return Path(str(row["Local Path"]))
