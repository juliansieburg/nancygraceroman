"""Einfache Apertur-Photometrie und Lichtkurven-Aufbau fuer Roman-WFI-Bilder.

Ziel ist NICHT eine praezisionsastrometrische/-photometrische Pipeline wie
die offizielle romancal-Kalibrierung, sondern ein einfacher, nachvollziehbarer
Weg, um aus mehreren Epochen desselben Feldes echte Helligkeits-Zeitreihen
(Lichtkurven) zu bauen -- als Machbarkeitstest fuer die Suche nach
veraenderlichen Objekten.

Sterne werden ueber die Weltkoordinaten (RA/Dec) verfolgt, nicht ueber feste
Pixel-Positionen: Roman liefert pro Datei ein GWCS-Objekt
(`datamodel.meta.wcs`), das Pixel- in Himmelskoordinaten umrechnet (und
umgekehrt via `.invert()`). Das macht die Zuordnung robust gegenueber
kleinen Pointing-Unterschieden/Dithern zwischen den Epochen.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.stats import sigma_clipped_stats
from astropy.table import Table


@dataclass
class ReferenceStar:
    """Ein Referenzstern, definiert durch seine Himmelsposition."""

    star_id: int
    ra: float
    dec: float
    ref_flux: float


def detect_reference_stars(
    data: np.ndarray,
    wcs,
    *,
    n_stars: int = 20,
    fwhm: float = 2.5,
    threshold_sigma: float = 15.0,
    edge_margin: int = 50,
) -> list[ReferenceStar]:
    """Findet die hellsten, isolierten Sterne in einem Referenzbild.

    Parameters
    ----------
    data:
        2D-Bilddaten (z.B. datamodel.data).
    wcs:
        Das GWCS-Objekt der Referenzaufnahme (datamodel.meta.wcs), um
        Pixelpositionen in RA/Dec umzuwandeln.
    n_stars:
        Anzahl der hellsten Sterne, die zurueckgegeben werden.
    fwhm:
        Erwartete Halbwertsbreite der Punktbildfunktion in Pixeln (Startwert
        fuer die Sternsuche, kein praeziser PSF-Fit).
    threshold_sigma:
        Detektionsschwelle in Einheiten der Hintergrundrauschen-Standard-
        abweichung.
    edge_margin:
        Mindestabstand vom Bildrand in Pixeln, um Randeffekte zu vermeiden.
    """
    from photutils.detection import DAOStarFinder

    mean, median, std = sigma_clipped_stats(data, sigma=3.0)
    finder = DAOStarFinder(fwhm=fwhm, threshold=threshold_sigma * std)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        return []

    sources.sort("flux")
    sources.reverse()

    ny, nx = data.shape
    stars: list[ReferenceStar] = []
    for row in sources:
        x, y = float(row["x_centroid"]), float(row["y_centroid"])
        if x < edge_margin or x > nx - edge_margin or y < edge_margin or y > ny - edge_margin:
            continue
        ra, dec = wcs(x, y)
        stars.append(ReferenceStar(star_id=len(stars), ra=ra, dec=dec, ref_flux=float(row["flux"])))
        if len(stars) >= n_stars:
            break

    return stars


def aperture_flux_at_radec(
    data: np.ndarray,
    wcs,
    ra: float,
    dec: float,
    *,
    aperture_radius: float = 5.0,
    annulus_radii: tuple[float, float] = (8.0, 12.0),
) -> dict:
    """Misst den Fluss an einer gegebenen Himmelsposition per Apertur-Photometrie.

    Rechnet RA/Dec ueber `wcs.invert()` in Pixelkoordinaten der jeweiligen
    Aufnahme um, misst dann die Summe innerhalb einer Kreis-Apertur und zieht
    den lokalen Himmelshintergrund ab (Median in einem Ring um die Apertur).

    Returns
    -------
    dict mit x, y (Pixelposition in dieser Aufnahme), flux (hintergrund-
    bereinigt), background (Median-Hintergrund pro Pixel) und n_pix
    (Anzahl Pixel in der Apertur).
    """
    from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture

    x, y = wcs.invert(ra, dec)

    aperture = CircularAperture((x, y), r=aperture_radius)
    annulus = CircularAnnulus((x, y), r_in=annulus_radii[0], r_out=annulus_radii[1])

    bkg_stats = ApertureStats(data, annulus, sigma_clip=None)
    bkg_median = float(bkg_stats.median)

    ap_stats = ApertureStats(data, aperture, sigma_clip=None)
    n_pix = float(ap_stats.sum_aper_area.value) if hasattr(ap_stats.sum_aper_area, "value") else float(ap_stats.sum_aper_area)
    flux = float(ap_stats.sum) - bkg_median * n_pix

    return {"x": float(x), "y": float(y), "flux": flux, "background": bkg_median, "n_pix": n_pix}


def light_curves_to_table(records: list[dict]) -> Table:
    """Wandelt eine Liste von Messungen (ein dict pro Stern/Epoche) in eine Tabelle um."""
    return Table(rows=records, names=list(records[0].keys())) if records else Table()


def flag_variable_stars(lc_table: Table, *, min_points: int = 5, sigma_threshold: float = 4.0) -> Table:
    """Markiert Sterne, deren Helligkeitsstreuung signifikant ueber dem Messrauschen liegt.

    Fuer jeden Stern (gruppiert nach star_id) wird die robuste Streuung
    (normalized median absolute deviation, MAD) der Flussmessungen mit dem
    aus Poisson-/Hintergrundrauschen erwarteten Messfehler verglichen. Ein
    hoher Wert von `excess_sigma` deutet auf echte Variabilitaet hin statt
    nur auf Messrauschen.

    Das ist eine einfache, transparente Heuristik -- kein vollwertiger
    Variabilitaetsindex (wie Stetson J/K) und ersetzt keine visuelle
    Pruefung der Lichtkurven.
    """
    from astropy.stats import median_absolute_deviation

    results = []
    for star_id in sorted(set(lc_table["star_id"])):
        sub = lc_table[lc_table["star_id"] == star_id]
        if len(sub) < min_points:
            continue

        flux = np.asarray(sub["flux"], dtype=float)
        median_flux = float(np.median(flux))
        if median_flux <= 0:
            continue

        mad_std = float(median_absolute_deviation(flux)) * 1.4826  # robuste sigma-Schaetzung
        # erwartetes Rauschen aus Photonenstatistik: sqrt(median flux), als grobe untere Grenze
        expected_noise = max(float(np.sqrt(abs(median_flux))), 1.0)
        excess_sigma = mad_std / expected_noise

        results.append(
            {
                "star_id": star_id,
                "n_points": len(sub),
                "median_flux": median_flux,
                "mad_std": mad_std,
                "expected_noise": expected_noise,
                "excess_sigma": excess_sigma,
                "fractional_rms": mad_std / median_flux,
            }
        )

    table = Table(rows=results) if results else Table()
    if len(table) > 0:
        table.sort("excess_sigma")
        table.reverse()
    return table
