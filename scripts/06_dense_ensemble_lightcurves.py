#!/usr/bin/env python3
"""Dichtere Zeitabdeckung + Ensemble-/Differenzphotometrie fuer CAR 166.

Hintergrund (siehe README Schritt 6): Schritte 3/5 nutzten nur 20 von
tatsaechlich ~860 verfuegbaren Epochen pro Detektor (linspace-Unterstichprobe).
Die Katalogdaten zeigen, dass CAR 166 in Wirklichkeit aus nur ZWEI Visits
besteht (eine ~7h-, eine ~21h-Beobachtungsblock, 12 Tage dazwischen), aber
INNERHALB jedes Visits mit sehr feiner Kadenz (~2 Minuten) beobachtet wird.
Das heisst: "laengere Zeitbasis" gibt es im oeffentlichen CAR-166-Katalog
nicht (13.18 Tage sind bereits die laengste verfuegbare Basis unter den
vier Programmen in data/roman_public_bulge_timedomain_observations.csv),
aber eine deutlich DICHTERE Abtastung innerhalb der beiden Visits schon --
das erlaubt (a) kurzperiodische Variabilitaet innerhalb eines Visits zu
sehen, die die 20-Epochen-Stichprobe komplett verpasst haette, und (b)
genug Punkte pro Epoche fuer eine Ensemble-Differenzphotometrie, die den
in Schritt 3/6 gefundenen Visit-zu-Visit-Kalibrierungs-Offset herausrechnet.

Umfang (Zeit-/Speicherbudget): Nur WFI01 (validierte Referenz aus Schritt 3)
und WFI02 (dort lag der einzige "Kandidat" aus Schritt 6), je ~75 Epochen
pro Visit (150 pro Detektor, 300 insgesamt) -- mehr ist im 2h-Zeitbudget
dieses Laufs nicht realistisch. Weiterhin: nur eine Aufnahme gleichzeitig
auf der Platte, sofort nach Gebrauch geloescht.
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
    ensemble_detrend,
    flag_variable_stars,
)
from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CATALOG_CSV = ROOT / "data" / "roman_public_bulge_timedomain_observations.csv"
DOWNLOAD_DIR = ROOT / "downloads"
LIGHTCURVE_CSV = ROOT / "data" / "roman_lightcurves_car166_dense.csv"
VARIABLE_RAW_CSV = ROOT / "data" / "roman_variable_candidates_car166_dense_raw.csv"
VARIABLE_DETRENDED_CSV = ROOT / "data" / "roman_variable_candidates_car166_dense_detrended.csv"
PREVIEW_PNG = ROOT / "data" / "roman_lightcurves_dense_preview.png"

FIELD_OBS_TITLE = "CAR 166: Crowded Field Time Series"
DETECTORS = ["wfi01", "wfi02"]
N_PER_VISIT = 75
VISIT_GAP_DAYS = 0.5
N_REFERENCE_STARS = 20


def select_dense_epochs(detector: str) -> pd.DataFrame:
    """Waehlt bis zu N_PER_VISIT gleichmaessig verteilte Epochen aus JEDEM
    Visit (statt linspace ueber die gesamte Zeitspanne wie in Schritt 3/5,
    was die feine Innerhalb-Visit-Kadenz ignoriert hat)."""
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub[sub["detector"] == detector].sort_values("t_min").reset_index(drop=True)

    dt = sub["t_min"].diff().to_numpy()
    gap_idx = np.where(dt > VISIT_GAP_DAYS)[0]
    boundaries = [0] + list(gap_idx) + [len(sub)]

    chosen = []
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        block = sub.iloc[start:end]
        n = min(N_PER_VISIT, len(block))
        idx = sorted(set(np.linspace(0, len(block) - 1, n).astype(int)))
        chosen.append(block.iloc[idx])
    return pd.concat(chosen).reset_index(drop=True)


def download_cal_file(obs_id: str) -> Path:
    missions = MastMissions(mission="roman")
    filename = f"{obs_id}_cal.asdf"
    status, msg, url = missions.download_file(filename, local_path=str(DOWNLOAD_DIR))
    if status != "COMPLETE":
        raise RuntimeError(f"Download fehlgeschlagen fuer {filename}: {msg}")
    return DOWNLOAD_DIR / filename


def process_detector(detector: str) -> Table | None:
    epochs = select_dense_epochs(detector)
    print(f"\n=== Detektor {detector}: {len(epochs)} Epochen (dicht, pro Visit), "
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
    print(f"\nLichtkurven-Tabelle (dicht) gespeichert unter {LIGHTCURVE_CSV} "
          f"({len(lc_table)} Messungen, davon {n_bad} als NaN markiert)")

    raw_variable = flag_variable_stars(lc_table)
    raw_variable.write(VARIABLE_RAW_CSV, format="ascii.csv", overwrite=True)
    print(f"\n--- Rohfluss-Kandidaten (ohne Ensemble-Korrektur) ---")
    print(f"{len(raw_variable)} Kandidaten, gespeichert unter {VARIABLE_RAW_CSV}")
    if len(raw_variable) > 0:
        print(raw_variable)

    detrended = ensemble_detrend(lc_table)
    detrended.write(ROOT / "data" / "roman_lightcurves_car166_dense_detrended.csv",
                     format="ascii.csv", overwrite=True)
    detrended_variable = flag_variable_stars(detrended, flux_col="flux_detrended")
    detrended_variable.write(VARIABLE_DETRENDED_CSV, format="ascii.csv", overwrite=True)
    print(f"\n--- Kandidaten NACH Ensemble-Differenzphotometrie ---")
    print(f"{len(detrended_variable)} Kandidaten, gespeichert unter {VARIABLE_DETRENDED_CSV}")
    if len(detrended_variable) > 0:
        print(detrended_variable)

    plot_comparison(lc_table, detrended, raw_variable, detrended_variable)


def plot_comparison(lc_table, detrended, raw_variable, detrended_variable) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    candidate_ids = set()
    if len(raw_variable) > 0:
        candidate_ids.update(raw_variable["star_id"][: min(4, len(raw_variable))])
    if len(detrended_variable) > 0:
        candidate_ids.update(detrended_variable["star_id"][: min(4, len(detrended_variable))])

    if not candidate_ids:
        print("Keine Kandidaten (roh oder detrended) -- kein Plot erzeugt.")
        return

    candidate_ids = sorted(candidate_ids)
    fig, axes = plt.subplots(len(candidate_ids), 2, figsize=(11, 2.4 * len(candidate_ids)), sharex="col")
    if len(candidate_ids) == 1:
        axes = axes.reshape(1, 2)

    for row_axes, star_id in zip(axes, candidate_ids):
        ax_raw, ax_det = row_axes
        sub = lc_table[lc_table["star_id"] == star_id]
        sub = sub[np.isfinite(sub["flux"])]
        sub = sub[np.argsort(sub["mjd"])]
        ax_raw.errorbar(sub["mjd"], sub["flux"], yerr=np.sqrt(np.abs(sub["flux"])), fmt="o", ms=3, capsize=1)
        ax_raw.set_title(f"{star_id}, roh, n={len(sub)}", fontsize=8)
        ax_raw.set_ylabel("Fluss [DN/s]")

        subd = detrended[detrended["star_id"] == star_id]
        subd = subd[np.isfinite(subd["flux_detrended"])]
        subd = subd[np.argsort(subd["mjd"])]
        ax_det.errorbar(subd["mjd"], subd["flux_detrended"],
                         yerr=np.sqrt(np.abs(subd["flux_detrended"])), fmt="o", ms=3, capsize=1, color="tab:orange")
        ax_det.set_title(f"{star_id}, detrended, n={len(subd)}", fontsize=8)

    axes[-1, 0].set_xlabel("MJD")
    axes[-1, 1].set_xlabel("MJD")
    fig.tight_layout()
    fig.savefig(PREVIEW_PNG, dpi=130)
    plt.close(fig)
    print(f"Vergleichsplot (roh vs. detrended) gespeichert unter {PREVIEW_PNG}")


if __name__ == "__main__":
    main()
