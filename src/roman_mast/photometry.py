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


def _box_has_bad_pixels(dq: np.ndarray | None, x: int, y: int, half: int) -> bool:
    """Prueft, ob ein Pixelblock um (x, y) SATURATED- oder DO_NOT_USE-Flags traegt."""
    if dq is None:
        return False

    from roman_datamodels.dqflags import pixel as dq_pixel

    ny, nx = dq.shape
    y0, y1 = max(0, y - half), min(ny, y + half + 1)
    x0, x1 = max(0, x - half), min(nx, x + half + 1)
    box = dq[y0:y1, x0:x1]
    bad_bits = int(dq_pixel.DO_NOT_USE) | int(dq_pixel.SATURATED)
    return bool(np.any((box.astype(np.int64) & bad_bits) != 0))


def detect_reference_stars(
    data: np.ndarray,
    wcs,
    *,
    dq: np.ndarray | None = None,
    n_stars: int = 20,
    fwhm: float = 2.5,
    threshold_sigma: float = 15.0,
    edge_margin: int = 50,
    saturation_check_radius: int = 4,
) -> list[ReferenceStar]:
    """Findet helle, isolierte und NICHT gesaettigte Sterne in einem Referenzbild.

    Parameters
    ----------
    data:
        2D-Bilddaten (z.B. datamodel.data).
    wcs:
        Das GWCS-Objekt der Referenzaufnahme (datamodel.meta.wcs), um
        Pixelpositionen in RA/Dec umzuwandeln.
    dq:
        Optionales Data-Quality-Array (datamodel.dq). Wenn gesetzt, werden
        Kandidaten verworfen, deren Kernpixel SATURATED- oder DO_NOT_USE-
        Flags tragen -- genau diese gesaettigten, hellsten Sterne fuehren
        sonst zu Artefakten: sobald ihre Kernpixel in manchen Epochen als
        DO_NOT_USE maskiert sind (NaN), bricht die gemessene Apertur-Summe
        kuenstlich ein, was wie starke "Variabilitaet" aussieht, aber nur
        ein Masking-Artefakt ist (siehe README, Abschnitt "Ergebnisse").
    n_stars:
        Anzahl der hellsten (nicht gesaettigten) Sterne, die zurueckgegeben werden.
    fwhm:
        Erwartete Halbwertsbreite der Punktbildfunktion in Pixeln (Startwert
        fuer die Sternsuche, kein praeziser PSF-Fit).
    threshold_sigma:
        Detektionsschwelle in Einheiten der Hintergrundrauschen-Standard-
        abweichung.
    edge_margin:
        Mindestabstand vom Bildrand in Pixeln, um Randeffekte zu vermeiden.
    saturation_check_radius:
        Radius (Pixel) um den Sternmittelpunkt, der auf SATURATED/DO_NOT_USE
        geprueft wird.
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
        if _box_has_bad_pixels(dq, int(round(x)), int(round(y)), saturation_check_radius):
            continue
        ra, dec = wcs(x, y)
        stars.append(ReferenceStar(star_id=len(stars), ra=ra, dec=dec, ref_flux=float(row["flux"])))
        if len(stars) >= n_stars:
            break

    return stars


def detect_all_sources(
    data: np.ndarray,
    wcs,
    *,
    dq: np.ndarray | None = None,
    fwhm: float = 2.5,
    threshold_sigma: float = 20.0,
    edge_margin: int = 50,
) -> Table:
    """Findet ALLE Quellen oberhalb der Schwelle in einem Bild (nicht nur die
    N hellsten), fuer die Suche nach bewegten Objekten (Asteroiden/TNOs):
    im Gegensatz zu `detect_reference_stars` werden keine Sterne verworfen,
    da ein bewegtes Objekt an jeder Helligkeit/Position auftreten kann.

    Returns
    -------
    `astropy.table.Table` mit Spalten x, y, ra, dec, flux -- eine Zeile pro
    detektierter Quelle.
    """
    from photutils.detection import DAOStarFinder

    mean, median, std = sigma_clipped_stats(data, sigma=3.0)
    finder = DAOStarFinder(fwhm=fwhm, threshold=threshold_sigma * std)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        return Table(names=["x", "y", "ra", "dec", "flux"])

    ny, nx = data.shape
    rows = []
    for row in sources:
        x, y = float(row["x_centroid"]), float(row["y_centroid"])
        if x < edge_margin or x > nx - edge_margin or y < edge_margin or y > ny - edge_margin:
            continue
        if _box_has_bad_pixels(dq, int(round(x)), int(round(y)), 4):
            continue
        ra, dec = wcs(x, y)
        rows.append({"x": x, "y": y, "ra": float(ra), "dec": float(dec), "flux": float(row["flux"])})

    if not rows:
        return Table(names=["x", "y", "ra", "dec", "flux"])
    return Table(rows=rows)


def aperture_flux_at_radec(
    data: np.ndarray,
    wcs,
    ra: float,
    dec: float,
    *,
    dq: np.ndarray | None = None,
    aperture_radius: float = 5.0,
    annulus_radii: tuple[float, float] = (8.0, 12.0),
) -> dict:
    """Misst den Fluss an einer gegebenen Himmelsposition per Apertur-Photometrie.

    Rechnet RA/Dec ueber `wcs.invert()` in Pixelkoordinaten der jeweiligen
    Aufnahme um, misst dann die Summe innerhalb einer Kreis-Apertur und zieht
    den lokalen Himmelshintergrund ab (Median in einem Ring um die Apertur).

    Wenn `dq` angegeben ist und innerhalb der Apertur SATURATED- oder
    DO_NOT_USE-Pixel liegen (z.B. durch einen zufaelligen Kosmic-Ray-Treffer
    oder Saettigung in dieser einzelnen Belichtung), wird `flux` als NaN und
    `bad_pixels=True` zurueckgegeben, statt eine kuenstlich zu niedrige Summe
    stillschweigend als echten Messwert auszugeben (NaN-Pixel wuerden sonst
    aus der Apertursumme herausfallen, obwohl sie oft gerade den hellsten
    PSF-Kern enthalten).

    Returns
    -------
    dict mit x, y (Pixelposition in dieser Aufnahme), flux (hintergrund-
    bereinigt, oder NaN bei bad_pixels), background (Median-Hintergrund pro
    Pixel), n_pix (Anzahl Pixel in der Apertur) und bad_pixels (bool).
    """
    from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture

    x, y = wcs.invert(ra, dec)

    if not (np.isfinite(x) and np.isfinite(y)):
        # Die Himmelsposition liegt ausserhalb des WCS-Gueltigkeitsbereichs
        # dieser Aufnahme (z.B. anderer Pointing/Dither-"Visit" als die
        # Referenzaufnahme) -- kein Messwert, kein Fehler.
        return {
            "x": float("nan"),
            "y": float("nan"),
            "flux": float("nan"),
            "background": float("nan"),
            "n_pix": float("nan"),
            "bad_pixels": True,
        }

    aperture = CircularAperture((x, y), r=aperture_radius)
    annulus = CircularAnnulus((x, y), r_in=annulus_radii[0], r_out=annulus_radii[1])

    bkg_stats = ApertureStats(data, annulus, sigma_clip=None)
    bkg_median = float(bkg_stats.median)

    ap_stats = ApertureStats(data, aperture, sigma_clip=None)
    n_pix = float(ap_stats.sum_aper_area.value) if hasattr(ap_stats.sum_aper_area, "value") else float(ap_stats.sum_aper_area)

    bad_pixels = False
    if dq is not None:
        bad_pixels = _box_has_bad_pixels(dq, int(round(x)), int(round(y)), int(round(aperture_radius)))

    flux = float("nan") if bad_pixels else float(ap_stats.sum) - bkg_median * n_pix

    return {
        "x": float(x),
        "y": float(y),
        "flux": flux,
        "background": bkg_median,
        "n_pix": n_pix,
        "bad_pixels": bad_pixels,
    }


def _full_frame_bad_mask(dq: np.ndarray | None) -> np.ndarray | None:
    """Wandelt ein DQ-Array in eine volle Boolean-Maske (True = SATURATED/DO_NOT_USE)."""
    if dq is None:
        return None
    from roman_datamodels.dqflags import pixel as dq_pixel

    bad_bits = int(dq_pixel.DO_NOT_USE) | int(dq_pixel.SATURATED)
    return (dq.astype(np.int64) & bad_bits) != 0


def build_effective_psf(
    data: np.ndarray,
    *,
    dq: np.ndarray | None = None,
    fwhm: float = 2.5,
    threshold_sigma: float = 15.0,
    cutout_size: int = 25,
    oversampling: int = 2,
    max_stars: int = 40,
    edge_margin: int = 60,
    min_separation: float = 20.0,
):
    """Baut ein empirisches PSF-Modell (ePSF) aus hellen, isolierten,
    NICHT gesaettigten Sternen im Bild (`photutils.psf.EPSFBuilder`).

    EXPERIMENTELL -- bewusst nicht im Haupt-Workflow verwendet. Der
    naheliegende Plan war, damit auch Sterne zu vermessen, deren PSF-Kern
    in einzelnen Epochen teilweise gesaettigt ist (PSF-Anpassung nur auf
    den ungesaettigten Fluegel-Pixeln, via `mask`). Ein Test an echten
    CAR-166-Daten (siehe README, Abschnitt "Schritt 5") zeigte aber: Die
    Flussamplitude der PSF-Anpassung ist in diesem dichten Feld instabil
    (Abweichungen zwischen Epochen von 50 % bis zu unphysikalisch
    negativen Werten) -- und zwar nicht nur bei stark gesaettigten
    Sternen, sondern auch bei normal hellen. Das ist kein Bug-Fix-Kandidat
    fuer einen schnellen Nachmittag, sondern braucht entweder ein feineres
    ePSF-Modell (hoeheres Oversampling, mehr Referenzsterne, robustere
    lokale Hintergrundschaetzung) oder echtes simultanes Multi-Stern-
    Fitting ueber `SourceGrouper`. Diese Funktionen bleiben im Code als
    dokumentierter, ehrlicher Ausgangspunkt fuer diese Weiterentwicklung,
    werden aber NICHT von `scripts/03_build_lightcurves.py` genutzt.

    Parameters
    ----------
    min_separation:
        Mindestabstand (Pixel) zum naechsten anderen detektierten Stern,
        damit ein Kandidat als "isoliert" gilt (sonst verzerrt ein
        Nachbarstern das PSF-Modell).
    """
    from astropy.nddata import NDData
    from photutils.detection import DAOStarFinder
    from photutils.psf import EPSFBuilder, extract_stars

    mean, median, std = sigma_clipped_stats(data, sigma=3.0)
    finder = DAOStarFinder(fwhm=fwhm, threshold=threshold_sigma * std)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        raise ValueError("Keine Quellen fuer den PSF-Aufbau gefunden.")

    sources.sort("flux")
    sources.reverse()

    xs = np.asarray(sources["x_centroid"], dtype=float)
    ys = np.asarray(sources["y_centroid"], dtype=float)

    ny, nx = data.shape
    half = cutout_size // 2 + 2
    bad_mask = _full_frame_bad_mask(dq)

    def _box_is_bad(cx: int, cy: int) -> bool:
        if bad_mask is None:
            return False
        y0, y1 = max(0, cy - half), min(ny, cy + half + 1)
        x0, x1 = max(0, cx - half), min(nx, cx + half + 1)
        return bool(np.any(bad_mask[y0:y1, x0:x1]))

    chosen_x, chosen_y = [], []
    for x, y in zip(xs, ys):
        if x < edge_margin or x > nx - edge_margin or y < edge_margin or y > ny - edge_margin:
            continue
        if _box_is_bad(int(round(x)), int(round(y))):
            continue
        if chosen_x:
            dist = np.min(np.hypot(np.asarray(chosen_x) - x, np.asarray(chosen_y) - y))
            if dist < min_separation:
                continue
        # Nachbarn aus der vollen Quellliste ausschliessen (nicht nur bereits gewaehlte)
        other_dist = np.hypot(xs - x, ys - y)
        if np.sum(other_dist < min_separation) > 1:  # der Stern selbst zaehlt mit
            continue
        chosen_x.append(x)
        chosen_y.append(y)
        if len(chosen_x) >= max_stars:
            break

    if len(chosen_x) < 5:
        raise ValueError(
            f"Nur {len(chosen_x)} isolierte, nicht gesaettigte Sterne gefunden -- "
            "zu wenige fuer ein robustes ePSF-Modell."
        )

    stars_tbl = Table()
    stars_tbl["x"] = chosen_x
    stars_tbl["y"] = chosen_y

    nddata = NDData(data=data - median)
    stars = extract_stars(nddata, stars_tbl, size=cutout_size)

    builder = EPSFBuilder(oversampling=oversampling, maxiters=8, progress_bar=False)
    epsf, _fitted_stars = builder(stars)
    return epsf


def psf_flux_at_radec(
    data: np.ndarray,
    wcs,
    ra: float,
    dec: float,
    psf_model,
    *,
    dq: np.ndarray | None = None,
    fit_shape: tuple[int, int] = (7, 7),
    aperture_radius: float = 5.0,
) -> dict:
    """Misst den Fluss an einer Himmelsposition per PSF-Anpassung.

    EXPERIMENTELL, mit bekannten Stabilitaetsproblemen -- siehe
    Docstring von `build_effective_psf` und README, Abschnitt "Schritt 5".
    Nicht fuer echte Lichtkurven verwenden, ohne die Flusswerte vorher
    gegen eine unabhaengige Methode (z.B. `aperture_flux_at_radec`) zu
    pruefen.

    Im Unterschied zu `aperture_flux_at_radec` werden SATURATED/DO_NOT_USE-
    Pixel nicht als Totalausschluss behandelt, sondern der PSF-Anpassung
    als maskiert (ignoriert) uebergeben: Die Flussnormierung ergibt sich
    dann aus den verbleibenden, gueltigen PSF-Pixeln (meist die Fluegel)
    relativ zum bekannten PSF-Modell. Das erlaubt, auch Sterne mit
    teilweise gesaettigtem Kern noch sinnvoll zu vermessen.

    Returns
    -------
    dict mit x, y, flux, flux_err, n_masked_in_fit_window und einem
    `fit_failed`-Flag (True, wenn die Anpassung fehlschlug oder die
    Position ausserhalb des WCS-Gueltigkeitsbereichs lag).
    """
    from photutils.psf import PSFPhotometry

    x, y = wcs.invert(ra, dec)
    if not (np.isfinite(x) and np.isfinite(y)):
        return {
            "x": float("nan"), "y": float("nan"),
            "flux": float("nan"), "flux_err": float("nan"),
            "n_masked_in_fit_window": -1, "fit_failed": True,
        }

    bad_mask = _full_frame_bad_mask(dq)
    half_h, half_w = fit_shape[0] // 2, fit_shape[1] // 2
    ny, nx = data.shape
    y0, y1 = max(0, int(round(y)) - half_h), min(ny, int(round(y)) + half_h + 1)
    x0, x1 = max(0, int(round(x)) - half_w), min(nx, int(round(x)) + half_w + 1)
    n_masked = int(np.sum(bad_mask[y0:y1, x0:x1])) if bad_mask is not None else 0

    init_params = Table()
    init_params["x"] = [x]
    init_params["y"] = [y]

    psfphot = PSFPhotometry(psf_model, fit_shape=fit_shape, aperture_radius=aperture_radius)
    try:
        result = psfphot(data, mask=bad_mask, init_params=init_params)
    except Exception:
        return {
            "x": float(x), "y": float(y),
            "flux": float("nan"), "flux_err": float("nan"),
            "n_masked_in_fit_window": n_masked, "fit_failed": True,
        }

    if result is None or len(result) == 0:
        return {
            "x": float(x), "y": float(y),
            "flux": float("nan"), "flux_err": float("nan"),
            "n_masked_in_fit_window": n_masked, "fit_failed": True,
        }

    row = result[0]
    flux = float(row["flux_fit"])
    flux_err = float(row["flux_err"]) if np.isfinite(row["flux_err"]) else float("nan")
    return {
        "x": float(x), "y": float(y),
        "flux": flux, "flux_err": flux_err,
        "n_masked_in_fit_window": n_masked, "fit_failed": False,
    }


def light_curves_to_table(records: list[dict]) -> Table:
    """Wandelt eine Liste von Messungen (ein dict pro Stern/Epoche) in eine Tabelle um."""
    return Table(rows=records, names=list(records[0].keys())) if records else Table()


def ensemble_detrend(lc_table: Table, *, min_stars_per_epoch: int = 3) -> Table:
    """Entfernt einen gemeinsamen (multiplikativen) Trend pro Epoche, der alle
    Sterne desselben Bildes gleich betrifft -- z.B. die in README Schritt 3/6
    beschriebene Visit-zu-Visit-Kalibrierungssystematik.

    Fuer jeden Stern wird der Fluss zuerst auf seinen eigenen Median
    normiert (`normalized_flux`); der Median dieser normierten Fluesse ueber
    alle Sterne desselben Bildes zur selben Epoche ist der
    `epoch_correction`-Faktor. `flux_detrended = flux / epoch_correction`
    behaelt die urspruengliche Flussskala, aber ohne den gemeinsamen Trend.

    Annahme: Die meisten Sterne im Ensemble sind NICHT variabel, sodass der
    Median der normierten Fluesse den instrumentellen/kalibrierungsbedingten
    Anteil robust schaetzt statt durch einzelne echte Variable verzerrt zu
    werden. Epochen mit weniger als `min_stars_per_epoch` gueltigen Messungen
    bekommen keinen Korrekturfaktor (NaN) statt einer unzuverlaessigen
    Schaetzung aus zu wenigen Sternen.
    """
    import pandas as pd

    df = lc_table.to_pandas()
    group_star = ["detector", "star_id"] if "detector" in df.columns else ["star_id"]
    group_epoch = ["detector", "mjd"] if "detector" in df.columns else ["mjd"]

    star_median = df.groupby(group_star)["flux"].median().rename("star_median_flux")
    df = df.merge(star_median, on=group_star, how="left")
    df["normalized_flux"] = df["flux"] / df["star_median_flux"]

    valid = df[df["normalized_flux"].notna() & (df["star_median_flux"] > 0)]
    stats = valid.groupby(group_epoch)["normalized_flux"].agg(
        epoch_correction="median", n_stars_for_epoch="count"
    )
    stats.loc[stats["n_stars_for_epoch"] < min_stars_per_epoch, "epoch_correction"] = np.nan

    df = df.merge(stats[["epoch_correction", "n_stars_for_epoch"]], on=group_epoch, how="left")
    df["flux_detrended"] = df["flux"] / df["epoch_correction"]
    df = df.drop(columns=["normalized_flux", "star_median_flux"])
    return Table.from_pandas(df)


def flag_variable_stars(
    lc_table: Table, *, min_points: int = 5, sigma_threshold: float = 4.0, flux_col: str = "flux"
) -> Table:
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
        flux = np.asarray(sub[flux_col], dtype=float)
        flux = flux[np.isfinite(flux)]
        if len(flux) < min_points:
            continue

        median_flux = float(np.median(flux))
        if median_flux <= 0:
            continue

        mad_std = float(median_absolute_deviation(flux)) * 1.4826  # robuste sigma-Schaetzung
        # erwartetes Rauschen aus Photonenstatistik: sqrt(median flux), als grobe untere Grenze
        expected_noise = max(float(np.sqrt(abs(median_flux))), 1.0)
        excess_sigma = mad_std / expected_noise
        if excess_sigma < sigma_threshold:
            continue

        results.append(
            {
                "star_id": star_id,
                "n_points": len(flux),
                "n_points_total": len(sub),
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
