#!/usr/bin/env python3
"""Rendert eigene PNG-Vorschaubilder direkt aus den MAST-Rohdaten (ASDF).

Anders als die Presse-Highlightbilder in fotos_teleskop/nasa_pressebilder/
(offizielle, bearbeitete NASA/STScI-Release-Bilder) sind das hier
unbearbeitete, selbst gerenderte Grauskala-Vorschauen einzelner Roman-WFI-
Aufnahmen (Perzentil-Stretch, siehe roman_mast.visualize.save_preview_png) --
echte Rohdaten, die das Teleskop selbst aufgenommen hat, nur ohne jede
NASA-Bildbearbeitung.

Deckt alle vier oeffentlichen Roman-Programme ab, die im Katalog
(data/roman_public_bulge_timedomain_observations.csv) stehen, nicht nur
CAR 166. Speicherbudget wie ueberall in dieser Pipeline: nur eine Aufnahme
gleichzeitig auf der Platte, sofort nach dem Rendern geloescht.
"""
import json
import os
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402

from roman_mast.visualize import open_roman_asdf, save_preview_png, summarize_metadata  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CATALOG_CSV = ROOT / "data" / "roman_public_bulge_timedomain_observations.csv"
DOWNLOAD_DIR = ROOT / "downloads"
OUT_DIR = ROOT / "fotos_teleskop" / "eigene_vorschaubilder"

# Programm -> wie viele Detektoren (jeweils die erste verfuegbare Epoche).
# CAR 166 ist unser Hauptfeld (schon ausfuehrlich analysiert) -> alle 18;
# die anderen drei nur eine Auswahl, fuer Abwechslung in Feld/Kadenz.
PROGRAMS = {
    "CAR 166: Crowded Field Time Series": 18,
    "CAR-910 Early GBTDS observations": 4,
    "CAR-912 Time series of a second crowded field": 4,
    "CAR-167: Crowded Field Guiding": 4,
}


def select_first_epoch_per_detector(obs_title: str, n_detectors: int) -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == obs_title].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub.sort_values("t_min")
    detectors = sorted(sub["detector"].dropna().unique())[:n_detectors]
    rows = [sub[sub["detector"] == d].iloc[0] for d in detectors]
    return pd.DataFrame(rows)


def download_cal_file(obs_id: str) -> Path:
    missions = MastMissions(mission="roman")
    filename = f"{obs_id}_cal.asdf"
    status, msg, url = missions.download_file(filename, local_path=str(DOWNLOAD_DIR))
    if status != "COMPLETE":
        raise RuntimeError(f"Download fehlgeschlagen fuer {filename}: {msg}")
    return DOWNLOAD_DIR / filename


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    index_rows = []

    for obs_title, n_detectors in PROGRAMS.items():
        epochs = select_first_epoch_per_detector(obs_title, n_detectors)
        program_slug = obs_title.split(":")[0].strip().replace(" ", "_").lower()
        print(f"\n=== {obs_title}: {len(epochs)} Detektoren ===")

        for _, row in epochs.iterrows():
            obs_id = row["obs_id"]
            detector = row["detector"]
            local_path = None
            try:
                local_path = download_cal_file(obs_id)
                dm = open_roman_asdf(local_path)
                meta = summarize_metadata(dm)

                fname = f"{program_slug}_{detector}.png"
                out_path = OUT_DIR / fname
                save_preview_png(dm, out_path, cmap="gray")
                print(f"  [{detector}] -> {fname}")

                index_rows.append(
                    {
                        "dateiname": fname,
                        "programm": obs_title,
                        "detector": detector,
                        "obs_id": obs_id,
                        "mjd": float(row["t_min"]),
                        "optical_element": meta.get("optical_element", ""),
                        "target_ra": meta.get("target_ra", ""),
                        "target_dec": meta.get("target_dec", ""),
                    }
                )
            except Exception:  # noqa: BLE001
                print(f"  [{detector}] FEHLER, wird uebersprungen:")
                traceback.print_exc()
            finally:
                if local_path is not None and local_path.exists():
                    os.remove(local_path)

    index_csv = OUT_DIR / "index.csv"
    pd.DataFrame(index_rows).to_csv(index_csv, index=False)
    print(f"\n{len(index_rows)} Vorschaubilder gerendert, Index unter {index_csv}")


if __name__ == "__main__":
    main()
