"""Oeffnen von Roman-WFI-ASDF-Dateien und Erzeugen eines PNG-Vorschaubilds.

Verwendet das roman_datamodels-Paket, das speziell fuer die ASDF-Dateien der
Roman-Mission entwickelt wurde (siehe
https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products/asdf-format-information).
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np


def open_roman_asdf(path: str | Path):
    """Oeffnet eine Roman-ASDF-Datei (z.B. *_cal.asdf, *_uncal.asdf) mit roman_datamodels."""
    import roman_datamodels as rdm

    return rdm.open(str(path))


def summarize_metadata(datamodel: Any) -> dict:
    """Extrahiert die wichtigsten Metadaten-Felder aus einem geoeffneten Roman-Datenmodell.

    Gibt ein einfaches dict zurueck, damit es leicht ausgegeben oder
    weiterverarbeitet werden kann.
    """
    meta = datamodel.meta
    info: dict[str, Any] = {}

    def _get(path: str):
        obj = meta
        for part in path.split("."):
            obj = getattr(obj, part, None)
            if obj is None:
                return None
        return obj

    info["exposure_start"] = _get("exposure.start_time")
    info["exposure_end"] = _get("exposure.end_time")
    info["optical_element"] = _get("instrument.optical_element")
    info["detector"] = _get("instrument.detector")
    info["target_ra"] = _get("target.ra") or _get("pointing.ra_v1")
    info["target_dec"] = _get("target.dec") or _get("pointing.dec_v1")
    info["program"] = _get("observation.program")
    info["calibration_software_version"] = _get("calibration_software_version")

    return {k: v for k, v in info.items() if v is not None}


def save_preview_png(
    datamodel: Any,
    out_path: str | Path,
    *,
    data_attr: str = "data",
    lower_percentile: float = 1.0,
    upper_percentile: float = 99.0,
    cmap: str = "viridis",
    dpi: int = 150,
) -> Path:
    """Erzeugt ein PNG-Vorschaubild einer Roman-WFI-Aufnahme.

    Die Helligkeitsskalierung erfolgt ueber ein Perzentil-Stretch (Standard:
    1.-99. Perzentil), das fuer astronomische Bilder mit wenigen sehr
    hellen Pixeln (Sterne, kosmische Strahlung) deutlich robuster ist als
    eine lineare Min/Max-Skalierung.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    array = np.asarray(getattr(datamodel, data_attr))
    finite = array[np.isfinite(array)]
    vmin, vmax = np.percentile(finite, [lower_percentile, upper_percentile])

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(array, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xlabel("x [pixel]")
    ax.set_ylabel("y [pixel]")
    ax.set_title(out_path.stem)
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)

    return out_path
