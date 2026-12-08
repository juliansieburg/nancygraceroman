#!/usr/bin/env python3
"""Wie scripts/03_build_lightcurves.py, aber ueber alle 18 WFI-Detektoren
des CAR-166-Feldes statt nur WFI01.

Motivation: Mit nur einem Detektor (20 Sterne) blieb nach der
Saettigungs-Maskierung (Schritt 3) kaum Stichprobe fuer eine
Variabilitaetssuche uebrig (nur 6 von 20 Sternen mit >=5 gueltigen
Punkten). Alle 18 Detektoren zusammen liefern eine 18x groessere
Sternstichprobe bei identischer Methode (validierte Apertur-Photometrie
aus Schritt 3) und Zeitbasis -- und Schritt 4 hat bereits gezeigt, dass
in jedem der 18 Detektoren reichlich bekannte veraenderliche Sterne
liegen.

Speicherbudget: Es wird weiterhin JEWEILS NUR EINE Aufnahme gleichzeitig
heruntergeladen und sofort danach wieder geloescht -- auch bei 18 x 20 =
360 Dateien bleibt der Plattenbedarf bei ca. 200 MB.

Ein einzelner Download-/Photometrie-Fehler bei einer Epoche beendet NICHT
den ganzen Lauf fuer einen Detektor -- die Epoche wird uebersprungen und
im Log vermerkt, damit ein einzelner transienter MAST-Fehler nicht
stundenlange Arbeit zunichte macht.
"""
import os
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.table import Table, vstack  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402

from roman_mast.photometry import (  # noqa: E402
    aperture_flux_at_radec,
    detect_reference_stars,
    flag_variable_stars,
)
from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CATALOG_CSV = ROOT / "data" / "roman_public_bulge_timedomain_observations.csv"
DOWNLOAD_DIR = ROOT / "downloads"
LIGHTCURVE_CSV = ROOT / "data" / "roman_lightcurves_car166_all_detectors.csv"
VARIABLE_CSV = ROOT / "data" / "roman_variable_candidates_car166_all_detectors.csv"
PREVIEW_PNG = ROOT / "data" / "roman_lightcurves_all_detectors_preview.png"

FIELD_OBS_TITLE = "CAR 166: Crowded Field Time Series"
DETECTORS = [f"wfi{i:02d}" for i in range(1, 19)]
N_EPOCHS = 20
N_REFERENCE_STARS = 20


def select_epochs(detector: str) -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub[sub["detector"] == detector].sort_values("t_min").reset_index(drop=True)

    idx = np.linspace(0, len(sub) - 1, N_EPOCHS).astype(int)
    idx = sorted(set(idx))
    return sub.iloc[idx].reset_index(drop=True)


def download_cal_file(obs_id: str) -> Path:
    missions = MastMissions(mission="roman")
    filename = f"{obs_id}_cal.asdf"
    status, msg, url = missions.download_file(filename, local_path=str(DOWNLOAD_DIR))
    if status != "COMPLETE":
        raise RuntimeError(f"Download fehlgeschlagen fuer {filename}: {msg}")
    return DOWNLOAD_DIR / filename


def process_detector(detector: str) -> Table | None:
    epochs = select_epochs(detector)
    print(f"\n=== Detektor {detector}: {len(epochs)} Epochen, "
          f"{epochs['t_min'].max() - epochs['t_min'].min():.2f} Tage ===")

    reference_stars = None
    records = []

    for i, row in epochs.iterrows():
        obs_id = row["obs_id"]
        mjd = float(row["t_min"])
        local_path = None
        try:
            local_path = download_cal_file(obs_id)
            dm = open_roman_asdf(local_path)
            data = np.asarray(dm.data, dtype=float)
            dq = np.asarray(dm.dq)
            wcs = dm.meta.wcs

            if reference_stars is None:
                reference_stars = detect_reference_stars(data, wcs, dq=dq, n_stars=N_REFERENCE_STARS)
                print(f"  [{detector}] {len(reference_stars)} Referenzsterne im ersten Bild.")
                if not reference_stars:
                    print(f"  [{detector}] keine nicht-gesaettigten Referenzsterne -- ueberspringe Detektor.")
                    return None

            for star in reference_stars:
                meas = aperture_flux_at_radec(data, wcs, star.ra, star.dec, dq=dq)
                records.append(
                    {
                        "detector": detector,
                        "star_id": star.star_id,
                        "ra": star.ra,
                        "dec": star.dec,
                        "mjd": mjd,
                        "obs_id": obs_id,
                        **meas,
                    }
                )
        except Exception:  # noqa: BLE001
            print(f"  [{detector}] FEHLER bei Epoche {obs_id}, wird uebersprungen:")
            traceback.print_exc()
        finally:
            if local_path is not None and local_path.exists():
                os.remove(local_path)

    if not records:
        return None
    print(f"  [{detector}] {len(records)} Messungen.")
    return Table(rows=records)


def main() -> None:
    all_tables = []
    for detector in DETECTORS:
        table = process_detector(detector)
        if table is not None:
            all_tables.append(table)

    if not all_tables:
        print("Keine Messungen in irgendeinem Detektor -- Abbruch.")
        return

    lc_table = vstack(all_tables)
    n_bad = int(np.sum(lc_table["bad_pixels"]))
    lc_table.write(LIGHTCURVE_CSV, format="ascii.csv", overwrite=True)
    print(f"\nGesamt-Lichtkurven-Tabelle gespeichert unter {LIGHTCURVE_CSV} "
          f"({len(lc_table)} Messungen aus {len(all_tables)} Detektoren, "
          f"davon {n_bad} als NaN markiert)")

    variable_table = flag_variable_stars(lc_table_with_unique_ids(lc_table))
    variable_table.write(VARIABLE_CSV, format="ascii.csv", overwrite=True)
    print(f"Variabilitaets-Kandidaten gespeichert unter {VARIABLE_CSV} ({len(variable_table)} Kandidaten)")
    if len(variable_table) > 0:
        print(variable_table)

    plot_top_candidates(lc_table_with_unique_ids(lc_table), variable_table)


def lc_table_with_unique_ids(lc_table: Table) -> Table:
    """flag_variable_stars gruppiert nach star_id, das ist aber nur pro
    Detektor eindeutig (0-19) -- fuer die detektoruebergreifende Analyse
    wird eine global eindeutige ID gebraucht."""
    table = lc_table.copy()
    table["star_id"] = [f"{d}_{s}" for d, s in zip(table["detector"], table["star_id"])]
    return table


def plot_top_candidates(lc_table: Table, variable_table: Table) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(variable_table) == 0:
        print("Keine Sterne ueberschreiten die Signifikanzschwelle -- kein Plot erzeugt.")
        return

    n_show = min(8, len(variable_table))
    top_ids = list(variable_table["star_id"][:n_show])

    fig, axes = plt.subplots(n_show, 1, figsize=(8, 2.2 * n_show), sharex=True)
    if n_show == 1:
        axes = [axes]

    for ax, star_id in zip(axes, top_ids):
        sub = lc_table[lc_table["star_id"] == star_id]
        sub = sub[np.isfinite(sub["flux"])]
        sub = sub[np.argsort(sub["mjd"])]
        excess = variable_table[variable_table["star_id"] == star_id]["excess_sigma"][0]
        ax.errorbar(sub["mjd"], sub["flux"], yerr=np.sqrt(np.abs(sub["flux"])), fmt="o", ms=4, capsize=2)
        ax.set_ylabel("Fluss [DN/s]")
        ax.set_title(f"{star_id}, n={len(sub)}, excess_sigma={excess:.1f}", fontsize=9)

    axes[-1].set_xlabel("MJD")
    fig.tight_layout()
    fig.savefig(PREVIEW_PNG, dpi=130)
    plt.close(fig)
    print(f"Plot gespeichert unter {PREVIEW_PNG}")


if __name__ == "__main__":
    main()
