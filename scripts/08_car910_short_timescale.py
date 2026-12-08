#!/usr/bin/env python3
"""Kurzzeit-Variabilitaet in CAR-910 (Early GBTDS observations).

Hintergrund: CAR-910 wurde urspruenglich als "speziell fuer Microlensing"
vermutet (galaktische Bulge, 6 Filter). Die tatsaechliche Zeitstruktur
(geprueft per t_min-Gruppierung nach Filter) zeigt aber: fuer WFI01 sind
alle 504 Epochen vollstaendig in GENAU 6 Bloecke aufgeteilt (84 Epochen
je Filter), die sich zu zwei "Farb-Visits" gruppieren:

  Visit 1 (Tag 0):   F062, F184, F213 -- je ~2.43h, direkt hintereinander
  Visit 2 (Tag ~4.5): F106, F129, F158 -- je ~2.43h, direkt hintereinander

Jeder Filter kommt also nur EINMAL vor (kein Wiederholungs-Sampling wie
bei CAR 166). Eine filterbasierte Lichtkurve ueber die volle 4.53-Tage-
Basis ist damit nicht moeglich -- das ist kein Monitoring-Programm,
sondern eine zweimalige Farbcharakterisierung. Was aber neu und bisher
nicht untersucht ist: innerhalb EINES Filterblocks gibt es 84 Epochen auf
einer Zeitskala von nur ~2.4 Stunden (~1.7 min Kadenz) -- das ist eine
deutlich kuerzere Zeitskala als alles bisher Untersuchte (13 Tage sparse,
oder dicht innerhalb der ~7h/~21h CAR-166-Visits) und eignet sich fuer
schnelle Transienten (z.B. kurzperiodische Bedeckungsveraenderliche,
Flares) in einem komplett anderen Himmelsfeld (galaktische Bulge).

Umfang: EIN Filterblock (F158, der letzte, 84 Epochen, ~2.43h) auf drei
Detektoren (wfi01, wfi05, wfi10 -- Streuung ueber das Array). Nur eine
Aufnahme gleichzeitig auf der Platte, sofort nach Gebrauch geloescht.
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
LIGHTCURVE_CSV = ROOT / "data" / "roman_lightcurves_car910_f158_short.csv"
VARIABLE_CSV = ROOT / "data" / "roman_variable_candidates_car910_f158_short.csv"
PREVIEW_PNG = ROOT / "data" / "roman_lightcurves_car910_short_preview.png"

FIELD_OBS_TITLE = "CAR-910 Early GBTDS observations"
FILTER = "F158"
DETECTORS = ["wfi01", "wfi05", "wfi10"]
N_REFERENCE_STARS = 20


def select_filter_block(detector: str) -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub[(sub["detector"] == detector) & (sub["filters"] == FILTER)]
    return sub.sort_values("t_min").reset_index(drop=True)


def download_cal_file(obs_id: str) -> Path:
    missions = MastMissions(mission="roman")
    filename = f"{obs_id}_cal.asdf"
    status, msg, url = missions.download_file(filename, local_path=str(DOWNLOAD_DIR))
    if status != "COMPLETE":
        raise RuntimeError(f"Download fehlgeschlagen fuer {filename}: {msg}")
    return DOWNLOAD_DIR / filename


def process_detector(detector: str) -> Table | None:
    epochs = select_filter_block(detector)
    print(f"\n=== Detektor {detector}, Filter {FILTER}: {len(epochs)} Epochen, "
          f"{(epochs['t_min'].max() - epochs['t_min'].min()) * 24:.2f}h Zeitspanne ===")
    if len(epochs) == 0:
        print(f"  [{detector}] keine Epochen fuer Filter {FILTER} -- ueberspringe.")
        return None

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


def lc_table_with_unique_ids(lc_table: Table) -> Table:
    table = lc_table.copy()
    table["star_id"] = [f"{d}_{s}" for d, s in zip(table["detector"], table["star_id"])]
    return table


def main() -> None:
    all_tables = []
    for detector in DETECTORS:
        table = process_detector(detector)
        if table is not None:
            all_tables.append(table)

    if not all_tables:
        print("Keine Messungen -- Abbruch.")
        return

    lc_table = vstack(all_tables)
    lc_table = lc_table_with_unique_ids(lc_table)
    n_bad = int(np.sum(lc_table["bad_pixels"]))
    lc_table.write(LIGHTCURVE_CSV, format="ascii.csv", overwrite=True)
    print(f"\nLichtkurven-Tabelle gespeichert unter {LIGHTCURVE_CSV} "
          f"({len(lc_table)} Messungen, davon {n_bad} als NaN markiert)")

    variable = flag_variable_stars(lc_table, min_points=20)
    variable.write(VARIABLE_CSV, format="ascii.csv", overwrite=True)
    print(f"\n--- Kandidaten (Kurzzeit, Filter {FILTER}, ~2.4h) ---")
    print(f"{len(variable)} Kandidaten, gespeichert unter {VARIABLE_CSV}")
    if len(variable) > 0:
        print(variable)

    plot_lightcurves(lc_table, variable)


def plot_lightcurves(lc_table, variable) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    candidate_ids = list(variable["star_id"][: min(6, len(variable))]) if len(variable) > 0 else []
    if not candidate_ids:
        # Zeige trotzdem ein paar Beispiel-Lichtkurven, auch ohne Kandidaten.
        candidate_ids = sorted(set(lc_table["star_id"]))[:4]

    fig, axes = plt.subplots(len(candidate_ids), 1, figsize=(8, 2.2 * len(candidate_ids)), sharex=True)
    if len(candidate_ids) == 1:
        axes = [axes]

    for ax, star_id in zip(axes, candidate_ids):
        sub = lc_table[lc_table["star_id"] == star_id]
        sub = sub[np.isfinite(sub["flux"])]
        sub = sub[np.argsort(sub["mjd"])]
        t_hours = (sub["mjd"] - sub["mjd"].min()) * 24
        ax.errorbar(t_hours, sub["flux"], yerr=np.sqrt(np.abs(sub["flux"])), fmt="o", ms=3, capsize=1)
        ax.set_title(f"{star_id}, n={len(sub)}", fontsize=8)
        ax.set_ylabel("Fluss [DN/s]")

    axes[-1].set_xlabel("Zeit seit Blockbeginn [h]")
    fig.tight_layout()
    fig.savefig(PREVIEW_PNG, dpi=130)
    plt.close(fig)
    print(f"Lichtkurven-Plot gespeichert unter {PREVIEW_PNG}")


if __name__ == "__main__":
    main()
