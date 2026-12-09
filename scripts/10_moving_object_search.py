#!/usr/bin/env python3
"""Suche nach bewegten Objekten (Asteroiden/TNOs) in CAR 166 (WFI01, Visit 2).

Anlass: Eine virale Social-Media-Behauptung, ein LLM habe in 44 Minuten
128 unkatalogisierte bewegte Objekte (davon 30 neue TNO-Kandidaten) in
oeffentlichen Roman-Daten gefunden, mit "0 Falsch-Treffern". Diese Zahlen
sind fuer eine automatisierte, unvalidierte Suche unplausibel optimistisch
(reale TNO-Funde brauchen Mehrfach-Nacht-Verknuepfung und MPC-Validierung).
Dieses Skript versucht dieselbe Grundidee seriös und mit unseren eigenen,
bereits erschlossenen Roman-Daten -- mit ehrlicher Berichterstattung,
egal was dabei herauskommt.

Methode: Sterne stehen (naeherungsweise) fest am Himmel; ein bewegtes
Solar-System-Objekt veraendert seine RA/Dec zwischen Epochen messbar.
1. Volle Quellendetektion (`detect_all_sources`, nicht nur die hellsten
   Sterne) in N Epochen von CAR 166 WFI01, Visit 2 (644 Epochen, 21.2h --
   die laengste verfuegbare Basislinie innerhalb einer Nacht).
2. Epoche 1 = Referenzkatalog ("stehendes Feld").
3. Jede folgende Epoche wird gegen die Referenz gematcht (Toleranz 1.5").
   Nicht gematchte Quellen = Kandidaten fuer diese Epoche.
4. Kandidaten werden ueber aufeinanderfolgende Epochen zu Tracks verkettet
   (naechster Nachbar innerhalb einer plausiblen Geschwindigkeits-
   Obergrenze). Ein Track zaehlt nur als Kandidat, wenn er >=4 Epochen
   umfasst UND sich mit einer linearen RA(t)/Dec(t)-Anpassung mit kleinem
   Residuum beschreiben laesst -- zufaellige Verwechslungen in diesem
   extrem dichten Feld (>10.000 Quellen selbst bei sehr hoher
   Detektionsschwelle) erzeugen so etwas ueber 4+ Epochen praktisch nie
   durch Zufall.

Datenbudget: Ein Bild gleichzeitig auf der Platte, sofort nach
Verarbeitung geloescht (wie in allen vorherigen Skripten dieses Repos).
"""
import os
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.coordinates import SkyCoord  # noqa: E402
from astropy.table import Table  # noqa: E402
import astropy.units as u  # noqa: E402
from astroquery.mast import MastMissions  # noqa: E402

from roman_mast.photometry import detect_all_sources  # noqa: E402
from roman_mast.visualize import open_roman_asdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CATALOG_CSV = ROOT / "data" / "roman_public_bulge_timedomain_observations.csv"
DOWNLOAD_DIR = ROOT / "downloads"
CANDIDATES_CSV = ROOT / "data" / "roman_moving_object_candidates_car166.csv"
PREVIEW_PNG = ROOT / "data" / "roman_moving_object_preview.png"

FIELD_OBS_TITLE = "CAR 166: Crowded Field Time Series"
DETECTOR = "wfi01"
N_EPOCHS = 12
THRESHOLD_SIGMA = 80.0
MATCH_TOLERANCE_ARCSEC = 1.5
MAX_LINK_SPEED_ARCSEC_PER_HOUR = 50.0
MIN_TRACK_EPOCHS = 4
MIN_TOTAL_MOTION_ARCSEC = 3.0
MAX_FIT_RESIDUAL_ARCSEC = 1.0


def select_visit2_epochs(detector: str, n: int) -> pd.DataFrame:
    df = pd.read_csv(CATALOG_CSV)
    sub = df[df["obs_title"] == FIELD_OBS_TITLE].copy()
    sub["detector"] = sub["obs_id"].str.extract(r"_(wfi\d+)_")
    sub = sub[sub["detector"] == detector].sort_values("t_min").reset_index(drop=True)

    dt = sub["t_min"].diff().to_numpy()
    gap_idx = np.where(dt > 0.3)[0]
    boundaries = [0] + list(gap_idx) + [len(sub)]
    # Visit 2 ist der laengste Block.
    blocks = [sub.iloc[s:e] for s, e in zip(boundaries[:-1], boundaries[1:])]
    visit2 = max(blocks, key=len)

    idx = sorted(set(np.linspace(0, len(visit2) - 1, n).astype(int)))
    return visit2.iloc[idx].reset_index(drop=True)


def download_cal_file(obs_id: str) -> Path:
    missions = MastMissions(mission="roman")
    filename = f"{obs_id}_cal.asdf"
    status, msg, url = missions.download_file(filename, local_path=str(DOWNLOAD_DIR))
    if status != "COMPLETE":
        raise RuntimeError(f"Download fehlgeschlagen fuer {filename}: {msg}")
    return DOWNLOAD_DIR / filename


def detect_epoch(obs_id: str) -> Table | None:
    local_path = None
    try:
        local_path = download_cal_file(obs_id)
        dm = open_roman_asdf(local_path)
        data = np.asarray(dm.data, dtype=float)
        dq = np.asarray(dm.dq)
        wcs = dm.meta.wcs
        return detect_all_sources(data, wcs, dq=dq, threshold_sigma=THRESHOLD_SIGMA)
    except Exception:  # noqa: BLE001
        print(f"  FEHLER bei Epoche {obs_id}, wird uebersprungen:")
        traceback.print_exc()
        return None
    finally:
        if local_path is not None and local_path.exists():
            os.remove(local_path)


def find_unmatched(reference: SkyCoord, catalog: Table) -> Table:
    """Quellen in `catalog`, die weiter als MATCH_TOLERANCE_ARCSEC vom
    naechsten Referenzkatalog-Eintrag entfernt sind -- Kandidaten."""
    coords = SkyCoord(ra=catalog["ra"] * u.deg, dec=catalog["dec"] * u.deg)
    idx, sep2d, _ = coords.match_to_catalog_sky(reference)
    mask = sep2d.arcsec > MATCH_TOLERANCE_ARCSEC
    return catalog[mask]


def link_tracks(epoch_candidates: list[tuple[float, Table]]) -> list[dict]:
    """Verkettet Kandidaten ueber Epochen zu Tracks per naechstem Nachbarn
    innerhalb einer Geschwindigkeits-Obergrenze."""
    if not epoch_candidates:
        return []

    # Aktive Tracks: Liste von Listen aus (mjd, ra, dec, flux).
    active_tracks: list[list[tuple]] = []
    finished_tracks: list[list[tuple]] = []

    first_mjd, first_cat = epoch_candidates[0]
    for row in first_cat:
        active_tracks.append([(first_mjd, float(row["ra"]), float(row["dec"]), float(row["flux"]))])

    for mjd, cat in epoch_candidates[1:]:
        if len(cat) == 0:
            continue
        cat_coords = SkyCoord(ra=cat["ra"] * u.deg, dec=cat["dec"] * u.deg)
        used = set()
        still_active = []
        for track in active_tracks:
            last_mjd, last_ra, last_dec, _ = track[-1]
            dt_hours = (mjd - last_mjd) * 24
            if dt_hours <= 0:
                still_active.append(track)
                continue
            max_sep_arcsec = MAX_LINK_SPEED_ARCSEC_PER_HOUR * dt_hours
            last_coord = SkyCoord(ra=last_ra * u.deg, dec=last_dec * u.deg)
            seps = last_coord.separation(cat_coords).arcsec
            best = np.argmin(seps)
            if seps[best] <= max_sep_arcsec and best not in used:
                used.add(best)
                new_track = track + [(mjd, float(cat["ra"][best]), float(cat["dec"][best]), float(cat["flux"][best]))]
                still_active.append(new_track)
            else:
                finished_tracks.append(track)
        # Neue, bisher ungenutzte Kandidaten starten eigene Tracks.
        for i, row in enumerate(cat):
            if i not in used:
                still_active.append([(mjd, float(row["ra"]), float(row["dec"]), float(row["flux"]))])
        active_tracks = still_active

    finished_tracks.extend(active_tracks)
    return [{"points": t} for t in finished_tracks if len(t) >= MIN_TRACK_EPOCHS]


def fit_linear_track(track: dict) -> dict | None:
    pts = track["points"]
    t = np.array([p[0] for p in pts])
    ra = np.array([p[1] for p in pts])
    dec = np.array([p[2] for p in pts])
    dec0 = dec.mean()
    x = (ra - ra.mean()) * np.cos(np.radians(dec0)) * 3600  # Bogensekunden, RA*cos(dec)
    y = (dec - dec.mean()) * 3600

    total_motion = np.hypot(x.max() - x.min(), y.max() - y.min())
    if total_motion < MIN_TOTAL_MOTION_ARCSEC:
        return None

    px = np.polyfit(t, x, 1)
    py = np.polyfit(t, y, 1)
    resid_x = x - np.polyval(px, t)
    resid_y = y - np.polyval(py, t)
    residual_rms = np.sqrt(np.mean(resid_x**2 + resid_y**2))
    if residual_rms > MAX_FIT_RESIDUAL_ARCSEC:
        return None

    speed_arcsec_per_hour = np.hypot(px[0], py[0]) / 24.0
    return {
        "n_epochs": len(pts),
        "t_min": t.min(),
        "t_max": t.max(),
        "ra_mean": ra.mean(),
        "dec_mean": dec.mean(),
        "total_motion_arcsec": total_motion,
        "speed_arcsec_per_hour": speed_arcsec_per_hour,
        "fit_residual_arcsec": residual_rms,
    }


def main() -> None:
    epochs = select_visit2_epochs(DETECTOR, N_EPOCHS)
    print(f"Teste {len(epochs)} Epochen von {DETECTOR}, Visit 2 "
          f"({(epochs['t_min'].max() - epochs['t_min'].min()) * 24:.2f}h Zeitspanne), "
          f"Detektionsschwelle {THRESHOLD_SIGMA} sigma.")

    reference_catalog = None
    epoch_candidates = []
    for i, row in epochs.iterrows():
        obs_id, mjd = row["obs_id"], float(row["t_min"])
        cat = detect_epoch(obs_id)
        if cat is None:
            continue
        print(f"  Epoche {i+1}/{len(epochs)} ({obs_id}): {len(cat)} Quellen gefunden.")
        if reference_catalog is None:
            reference_catalog = cat
            reference_coords = SkyCoord(ra=cat["ra"] * u.deg, dec=cat["dec"] * u.deg)
            continue
        unmatched = find_unmatched(reference_coords, cat)
        print(f"    davon {len(unmatched)} nicht im Referenzkatalog (Kandidaten dieser Epoche).")
        epoch_candidates.append((mjd, unmatched))

    if reference_catalog is None or not epoch_candidates:
        print("Keine verwertbaren Epochen -- Abbruch.")
        return

    tracks = link_tracks(epoch_candidates)
    print(f"\n{len(tracks)} Tracks mit >= {MIN_TRACK_EPOCHS} Epochen gefunden, pruefe lineare Bewegung...")

    results = []
    for track in tracks:
        fit = fit_linear_track(track)
        if fit is not None:
            results.append(fit)

    if results:
        out = pd.DataFrame(results).sort_values("n_epochs", ascending=False)
        out.to_csv(CANDIDATES_CSV, index=False)
        print(f"\n--- {len(results)} Kandidaten fuer bewegte Objekte ---")
        print(out.to_string())
        print(f"\nGespeichert unter {CANDIDATES_CSV}")
    else:
        pd.DataFrame(columns=["n_epochs", "t_min", "t_max", "ra_mean", "dec_mean",
                               "total_motion_arcsec", "speed_arcsec_per_hour",
                               "fit_residual_arcsec"]).to_csv(CANDIDATES_CSV, index=False)
        print("\nKeine Kandidaten, die alle Kriterien erfuellen "
              f"(>= {MIN_TRACK_EPOCHS} Epochen, lineare Bewegung, "
              f"Residuum < {MAX_FIT_RESIDUAL_ARCSEC}\").")
        print(f"(leere Ergebnisdatei gespeichert unter {CANDIDATES_CSV})")


if __name__ == "__main__":
    main()
