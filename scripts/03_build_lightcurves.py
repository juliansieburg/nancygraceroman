#!/usr/bin/env python3
"""Baut echte Helligkeits-Lichtkurven aus mehreren Epochen eines Roman-Feldes.

Zielfeld: CAR 166 "Crowded Field Time Series", ein wiederholt beobachtetes
Feld in der Grossen Magellanschen Wolke (LMC) -- klassisches Zielgebiet fuer
veraenderliche Sterne (Cepheiden, RR Lyrae) und historisch fuer Microlensing-
Durchmusterungen (MACHO/EROS). Siehe README.md fuer den wissenschaftlichen
Hintergrund.

Vorgehen (speicherschonend, respektiert das 2-GB-Budget dieser Pipeline):
Es wird JEWEILS NUR EINE Aufnahme (~200 MB) gleichzeitig heruntergeladen,
sofort photometrisch ausgewertet und danach wieder geloescht, bevor die
naechste Epoche geladen wird. So bleibt der Plattenbedarf unabhaengig von
der Anzahl der Epochen klein.

Sterne werden ueber ihre Himmelsposition (RA/Dec) zwischen den Epochen
verfolgt (robust gegenueber kleinen Pointing-Unterschieden), nicht ueber
feste Pixelkoordinaten.

WICHTIG: Dies ist ein einfacher Machbarkeitstest, keine praezisions-
photometrische Analyse. Die Variabilitaets-Flags muessen durch visuelle
Pruefung der Lichtkurven bestaetigt werden, bevor man von einer echten
Entdeckung spricht.
"""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.table import Table  # noqa: E402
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
LIGHTCURVE_CSV = ROOT / "data" / "roman_lightcurves_car166.csv"
VARIABLE_CSV = ROOT / "data" / "roman_variable_candidates_car166.csv"
PREVIEW_PNG = ROOT / "data" / "roman_lightcurves_preview.png"

FIELD_OBS_TITLE = "CAR 166: Crowded Field Time Series"
DETECTOR = "wfi01"
N_EPOCHS = 20
N_REFERENCE_STARS = 20


def select_epochs() -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub[sub["detector"] == DETECTOR].sort_values("t_min").reset_index(drop=True)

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


def main() -> None:
    epochs = select_epochs()
    print(f"Feld: {FIELD_OBS_TITLE}, Detektor {DETECTOR}")
    print(f"{len(epochs)} Epochen ausgewaehlt, Zeitspanne "
          f"{epochs['t_min'].min():.3f} - {epochs['t_min'].max():.3f} MJD "
          f"({epochs['t_min'].max() - epochs['t_min'].min():.2f} Tage)")

    reference_stars = None
    records = []

    for i, row in epochs.iterrows():
        obs_id = row["obs_id"]
        mjd = float(row["t_min"])
        print(f"[{i + 1}/{len(epochs)}] {obs_id} (MJD {mjd:.4f}) ...")

        local_path = download_cal_file(obs_id)
        try:
            dm = open_roman_asdf(local_path)
            data = np.asarray(dm.data, dtype=float)
            dq = np.asarray(dm.dq)
            wcs = dm.meta.wcs

            if reference_stars is None:
                reference_stars = detect_reference_stars(data, wcs, dq=dq, n_stars=N_REFERENCE_STARS)
                print(f"  -> {len(reference_stars)} nicht gesaettigte Referenzsterne im ersten Bild gefunden.")

            for star in reference_stars:
                meas = aperture_flux_at_radec(data, wcs, star.ra, star.dec, dq=dq)
                records.append(
                    {
                        "star_id": star.star_id,
                        "ra": star.ra,
                        "dec": star.dec,
                        "mjd": mjd,
                        "obs_id": obs_id,
                        **meas,
                    }
                )
        finally:
            if local_path.exists():
                os.remove(local_path)

    lc_table = Table(rows=records)
    n_bad = int(np.sum(lc_table["bad_pixels"]))
    lc_table.write(LIGHTCURVE_CSV, format="ascii.csv", overwrite=True)
    print(f"\nLichtkurven-Tabelle gespeichert unter {LIGHTCURVE_CSV} ({len(lc_table)} Messungen, "
          f"davon {n_bad} wegen SATURATED/DO_NOT_USE-Pixeln als NaN markiert)")

    variable_table = flag_variable_stars(lc_table)
    variable_table.write(VARIABLE_CSV, format="ascii.csv", overwrite=True)
    print(f"Variabilitaets-Kandidaten gespeichert unter {VARIABLE_CSV}")
    if len(variable_table) > 0:
        print(variable_table)

    plot_light_curves(lc_table, variable_table)


def plot_light_curves(lc_table: Table, variable_table: Table) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(variable_table) == 0:
        print("Keine Sterne ueberschreiten die Signifikanzschwelle (sigma_threshold) "
              "-- entweder zu wenige gueltige Messpunkte oder keine signifikante Variabilitaet.")
        print("Zeige stattdessen die am besten vermessenen Sterne (meiste gueltige "
              "Datenpunkte) zur visuellen Kontrolle.")
        n_valid = {
            star_id: int(np.sum(np.isfinite(np.asarray(
                lc_table[lc_table["star_id"] == star_id]["flux"], dtype=float
            ))))
            for star_id in sorted(set(lc_table["star_id"]))
        }
        top_ids = sorted(n_valid, key=n_valid.get, reverse=True)[:6]
        top_ids = [sid for sid in top_ids if n_valid[sid] >= 5]
        if not top_ids:
            print("Zu wenige gueltige Datenpunkte fuer irgendeinen Stern -- kein Plot erzeugt.")
            return
        excess_lookup = {}
    else:
        top_ids = list(variable_table["star_id"][: min(6, len(variable_table))])
        excess_lookup = {
            row["star_id"]: row["excess_sigma"] for row in variable_table
        }

    n_show = len(top_ids)
    fig, axes = plt.subplots(n_show, 1, figsize=(8, 2.2 * n_show), sharex=True)
    if n_show == 1:
        axes = [axes]

    for ax, star_id in zip(axes, top_ids):
        sub = lc_table[lc_table["star_id"] == star_id]
        sub = sub[np.isfinite(sub["flux"])]
        sub = sub[np.argsort(sub["mjd"])]
        ax.errorbar(
            sub["mjd"], sub["flux"],
            yerr=np.sqrt(np.abs(sub["flux"])),
            fmt="o", ms=4, capsize=2,
        )
        ax.set_ylabel("Fluss [DN/s]")
        excess = excess_lookup.get(star_id)
        title = f"star_id={star_id}, n={len(sub)}"
        if excess is not None:
            title += f", excess_sigma={excess:.1f}"
        ax.set_title(title, fontsize=9)

    axes[-1].set_xlabel("MJD")
    fig.tight_layout()
    fig.savefig(PREVIEW_PNG, dpi=130)
    plt.close(fig)
    print(f"Lichtkurven-Plot gespeichert unter {PREVIEW_PNG}")


if __name__ == "__main__":
    main()
