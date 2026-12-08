"""Download einzelner, kleiner Roman-WFI-Datenprodukte aus MAST.

Verwendet astroquery.mast.MastMissions (mission="roman"), den Roman-
spezifischen Such- und Download-Dienst von MAST. Dieser Dienst liefert
fuer ein Produkt eine kurzlebige, signierte S3-URL (Redirect auf einen
der "roman-hlpp-arch-stor-*"-Buckets); astroquery folgt dieser Umleitung
automatisch.

Hinweis zur Authentifizierung: Oeffentliche Roman-Daten sind kostenlos,
die Download-API von MAST verlangt aber einen MAST-API-Token (ebenfalls
kostenlos, Erzeugung unter https://auth.mast.stsci.edu/token). In einer
Claude-Code-Cloud-Umgebung wird dieser Token am saubersten als
"Network Secret" fuer den Host mast.stsci.edu (Header "Authorization",
Wert "Token <dein-token>") hinterlegt -- der Netzwerk-Proxy fuegt den
Header dann automatisch bei jeder Anfrage an mast.stsci.edu ein, ohne
dass der Token im Code oder in Dateien auftauchen muss.
"""
from __future__ import annotations

from pathlib import Path

from astropy.table import Row, Table
from astroquery.mast import MastMissions, Observations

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
    """Laedt ein einzelnes Roman-Datenprodukt ueber MastMissions herunter.

    Prueft vorab das 2-GB-Budget dieser Pipeline.

    Raises
    ------
    RomanDownloadBlocked
        Wenn MAST den Download verweigert (z.B. weil kein gueltiger
        MAST-Token als Network Secret fuer mast.stsci.edu hinterlegt ist).
    """
    download_dir = Path(download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)

    size = int(product_row["size"])
    if size > MAX_TOTAL_BYTES:
        raise ValueError(
            f"Produkt ist mit {size / 1e9:.2f} GB zu gross fuer das 2-GB-Budget dieser Pipeline."
        )

    filename = str(product_row["productFilename"])

    missions = MastMissions(mission="roman")
    status, msg, url = missions.download_file(filename, local_path=str(download_dir))

    if status != "COMPLETE":
        raise RomanDownloadBlocked(
            f"MAST hat den Download verweigert (Status={status}, Message={msg!r}, URL={url!r}).\n"
            "Pruefe, ob ein gueltiger MAST-API-Token als Network Secret fuer "
            "mast.stsci.edu (Header 'Authorization') hinterlegt ist -- siehe "
            "Modul-Docstring."
        )

    return download_dir / filename
