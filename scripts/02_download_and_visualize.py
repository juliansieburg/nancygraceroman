#!/usr/bin/env python3
"""Laedt ein einzelnes, kleines Roman-WFI-Datenprodukt herunter und visualisiert es.

Siehe README.md, Abschnitt "Bekannte Einschraenkung", zum aktuellen Stand
des Roman-Downloads via MAST.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from astroquery.mast import Observations  # noqa: E402

from roman_mast.download import (  # noqa: E402
    RomanDownloadBlocked,
    download_product,
    get_products,
    pick_small_product,
)
from roman_mast.query import query_roman_observations  # noqa: E402
from roman_mast.visualize import (  # noqa: E402
    open_roman_asdf,
    save_preview_png,
    summarize_metadata,
)

ROOT = Path(__file__).resolve().parents[1]
DOWNLOAD_DIR = ROOT / "downloads"
PREVIEW_PNG = ROOT / "data" / "roman_preview.png"


def main() -> None:
    print("Suche eine kalibrierte Level-2-Aufnahme (Filter F146) ...")
    obs = query_roman_observations(public_only=True, calib_level=2, filters="F146")
    print(f"  -> {len(obs)} Beobachtungen gefunden, nehme die erste.")

    products = get_products(obs[0])
    product = pick_small_product(products, prefer_subgroup="CAL", max_bytes=2 * 1024**3)
    print(f"  -> gewaehltes Produkt: {product['productFilename']} "
          f"({int(product['size']) / 1e6:.1f} MB)")

    try:
        local_path = download_product(product, DOWNLOAD_DIR)
    except RomanDownloadBlocked as exc:
        print()
        print("Download fehlgeschlagen:")
        print(exc)
        print()
        print("Siehe README.md, Abschnitt 'Bekannte Einschraenkung', fuer Details.")
        sys.exit(1)

    print(f"  -> heruntergeladen nach {local_path}")

    print("Oeffne Datei mit roman_datamodels ...")
    datamodel = open_roman_asdf(local_path)

    metadata = summarize_metadata(datamodel)
    print("Metadaten:")
    for key, value in metadata.items():
        print(f"  {key}: {value}")

    png_path = save_preview_png(datamodel, PREVIEW_PNG)
    print(f"Vorschaubild gespeichert unter {png_path}")


if __name__ == "__main__":
    main()
