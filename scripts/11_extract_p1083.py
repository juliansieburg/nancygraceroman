#!/usr/bin/env python3
"""Quellenkataloge fuer das Feld nahe der Ekliptik (Programm 1083, WFI01).

Schritt 1 der Suche nach bewegten Objekten: jedes Bild laden, alle Quellen
(auch laengliche Strichspuren) per Segmentierung erkennen, Katalog als CSV
speichern, Bild sofort wieder loeschen. Die Verknuepfung passiert in
12_link_p1083.py.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.convolution import Gaussian2DKernel, convolve_fft  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402
from photutils.background import Background2D  # noqa: E402
from photutils.segmentation import SourceCatalog, detect_sources  # noqa: E402

from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OBS_CSV = ROOT / "data" / "roman_public_observations_full.csv"
WORK = ROOT / "downloads" / "p1083"
DETECTOR = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
# Die drei Visits (F146, F106, F158) auf dieses Feld.
VISITS = tuple(f"r010830100{n}001001001_" for n in (1, 2, 3))
KEEP = bool(os.environ.get("KEEP_FRAMES"))  # Rohbilder fuer die Pruefschritte behalten
THRESHOLD_SIGMA = 3.0
MIN_PIXELS = 7


def frames() -> pd.DataFrame:
    df = pd.read_csv(OBS_CSV, low_memory=False)
    df = df[(df.proposal_id == 1083) & df.obs_id.str.contains(f"_{DETECTOR}_")]
    return df[df.obs_id.str.startswith(VISITS)].sort_values("t_min")[["obs_id", "filters", "t_min", "t_exptime"]]


def extract(obs_id: str, filt: str, mjd: float, exptime: float) -> str:
    out = WORK / f"{obs_id}.csv"
    if out.exists():
        return f"{obs_id}: schon vorhanden"
    path = WORK / f"{obs_id}_cal.asdf"
    try:
        status, msg, _ = MastMissions(mission="roman").download_file(path.name, local_path=str(path))
        if status != "COMPLETE":
            return f"{obs_id}: FEHLER Download {status} {msg}"
        dm = open_roman_asdf(path)
        data = np.array(dm.data, dtype=np.float32)
        bad = (np.asarray(dm.dq) & 1).astype(bool) | ~np.isfinite(data)
        bkg = Background2D(data, 128, mask=bad, exclude_percentile=80)
        sub = data - bkg.background
        sub[bad] = 0.0
        kernel = Gaussian2DKernel(1.0)
        smooth = convolve_fft(sub, kernel, allow_huge=True)
        noise = bkg.background_rms * np.sqrt(np.sum(kernel.array**2))
        seg = detect_sources(smooth, THRESHOLD_SIGMA * noise, n_pixels=MIN_PIXELS)
        cat = SourceCatalog(sub, seg, mask=bad)
        x, y = np.asarray(cat.x_centroid), np.asarray(cat.y_centroid)
        ra, dec = dm.meta.wcs(x, y)
        table = pd.DataFrame(
            {
                "x": x,
                "y": y,
                "ra": ra,
                "dec": dec,
                "flux": np.asarray(cat.segment_flux),
                "area": np.asarray(cat.area.value),
                "elongation": np.asarray(cat.elongation),
                "peak": np.asarray(cat.max_value),
                "filter": filt,
                "mjd": mjd + exptime / 2 / 86400,
            }
        ).dropna(subset=["ra", "dec"])
        table.to_csv(out, index=False)
        return f"{obs_id}: {len(table)} Quellen"
    except Exception as exc:  # noqa: BLE001
        return f"{obs_id}: FEHLER {type(exc).__name__}: {exc}"
    finally:
        if path.exists() and not KEEP:
            os.remove(path)


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    todo = frames()
    print(f"{len(todo)} Bilder ({DETECTOR})", flush=True)
    with ProcessPoolExecutor(max_workers=int(os.environ.get("WORKERS", 3))) as pool:
        jobs = [pool.submit(extract, *row) for row in todo.itertuples(index=False)]
        for job in as_completed(jobs):
            print(job.result(), flush=True)


if __name__ == "__main__":
    main()
