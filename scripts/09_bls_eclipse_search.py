#!/usr/bin/env python3
"""Box-Least-Squares-Suche nach periodischen Bedeckungen/Transits in CAR 166.

Hintergrund: Alle bisherigen Variabilitaets-Checks (Schritt 3, 6, 7) nutzen
eine MAD-basierte `excess_sigma`-Statistik, die auf insgesamt erhoehte
Streuung reagiert. Eine kurze, periodische Verdunkelung (Bedeckungs-
veraenderlicher, Transit), die nur einen kleinen Teil der Messpunkte
betrifft, kann darin leicht untergehen, wenn sie von vielen "normalen"
Punkten verduennt wird. Die Box-Least-Squares-Methode (astropy.timeseries.
BoxLeastSquares) ist dagegen genau auf solche kastenfoermigen,
periodischen Verdunkelungen spezialisiert -- die klassische Methode fuer
Kepler/TESS-Transitsuchen.

Datenbasis: die bereits in Schritt 7 heruntergeladene, dicht abgetastete
CAR-166-Lichtkurve fuer WFI01 (76 Epochen, 2 Visits mit ~5.2h/7.4h bzw.
~15.6 min Median-Kadenz) -- kein neuer MAST-Download notwendig. WFI02
lieferte in Schritt 7 keine Daten, daher nur WFI01.

Einschraenkung (wichtig fuer die Interpretation): Mit nur zwei kurzen,
12 Tage getrennten Visits sind nur Perioden robust pruefbar, die mehrere
vollstaendige Zyklen INNERHALB eines einzelnen Visits zeigen (max. ~0.4
Tage) -- fuer laengere Perioden reicht die Phasenabdeckung nicht aus, um
eine periodische Bedeckung von Zufallsrauschen zu unterscheiden.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.timeseries import BoxLeastSquares  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW_CSV = ROOT / "data" / "roman_lightcurves_car166_dense.csv"
DETRENDED_CSV = ROOT / "data" / "roman_lightcurves_car166_dense_detrended.csv"
RESULTS_CSV = ROOT / "data" / "roman_bls_candidates_car166.csv"
PREVIEW_PNG = ROOT / "data" / "roman_bls_preview.png"

MIN_POINTS = 15
MIN_PERIOD_DAYS = 0.06   # ~1.4h, > laengste getestete Transitdauer (astropy
                         # verlangt max(duration) < min(period))
MAX_PERIOD_DAYS = 0.45   # knapp unter dem kuerzeren Visit (~5.2h = 0.217d),
                         # etwas grosszuegiger fuer den laengeren Visit (~7.4h)
DURATIONS_DAYS = np.array([0.008, 0.015, 0.025, 0.04, 0.055])  # ~12 min bis ~1.3h
N_PERIODS = 4000
SNR_THRESHOLD = 7.0


def load_best_flux_per_star() -> dict[str, pd.DataFrame]:
    """Nimmt pro Stern die detrendete Lichtkurve, falls genug Punkte
    vorhanden sind, sonst die rohe -- beides wird unten tabelliert."""
    raw = pd.read_csv(RAW_CSV)
    det = pd.read_csv(DETRENDED_CSV)

    tables = {}
    for star_id in sorted(set(raw["star_id"])):
        r = raw[raw["star_id"] == star_id]
        r = r[np.isfinite(r["flux"])][["mjd", "flux"]].rename(columns={"flux": "flux_raw"})
        d = det[det["star_id"] == star_id]
        d = d[np.isfinite(d["flux_detrended"])][["mjd", "flux_detrended"]]
        merged = r.merge(d, on="mjd", how="left").sort_values("mjd")
        tables[star_id] = merged
    return tables


def run_bls_for_star(star_id: str, table: pd.DataFrame, flux_col: str) -> dict | None:
    sub = table[np.isfinite(table[flux_col])]
    if len(sub) < MIN_POINTS:
        return None

    t = sub["mjd"].to_numpy()
    y = sub[flux_col].to_numpy()
    y_norm = y / np.median(y)
    yerr = np.full_like(y_norm, np.std(y_norm))

    bls = BoxLeastSquares(t, y_norm, dy=yerr)
    periods = np.linspace(MIN_PERIOD_DAYS, MAX_PERIOD_DAYS, N_PERIODS)
    result = bls.power(periods, DURATIONS_DAYS, objective="snr")

    best_idx = np.argmax(result.power)
    best_period = float(result.period[best_idx])
    best_duration = float(result.duration[best_idx])
    best_t0 = float(result.transit_time[best_idx])
    snr = float(result.power[best_idx])
    depth = float(result.depth[best_idx])
    depth_err = float(result.depth_err[best_idx])

    stats = bls.compute_stats(best_period, best_duration, best_t0)
    n_in_transit = int(np.sum(np.asarray(stats["per_transit_count"]) > 0))

    return {
        "star_id": star_id,
        "flux_col": flux_col,
        "n_points": len(sub),
        "best_period_days": best_period,
        "best_duration_days": best_duration,
        "best_t0": best_t0,
        "snr": snr,
        "depth": depth,
        "depth_err": depth_err,
        "n_transits_with_data": n_in_transit,
        "table": sub,
    }


def main() -> None:
    tables = load_best_flux_per_star()
    results = []
    for star_id, table in tables.items():
        n_det = int(np.isfinite(table.get("flux_detrended", pd.Series(dtype=float))).sum())
        flux_col = "flux_detrended" if n_det >= MIN_POINTS else "flux_raw"
        res = run_bls_for_star(star_id, table, flux_col)
        if res is not None:
            results.append(res)
            print(f"{star_id} ({flux_col}, n={res['n_points']}): "
                  f"P={res['best_period_days']*24:.2f}h, dur={res['best_duration_days']*24:.2f}h, "
                  f"SNR={res['snr']:.2f}, depth={res['depth']:.4f}+-{res['depth_err']:.4f}, "
                  f"Transite mit Daten={res['n_transits_with_data']}")

    if not results:
        print("Keine Sterne mit genug Punkten fuer BLS -- Abbruch.")
        return

    out_rows = [{k: v for k, v in r.items() if k != "table"} for r in results]
    pd.DataFrame(out_rows).sort_values("snr", ascending=False).to_csv(RESULTS_CSV, index=False)
    print(f"\nErgebnisse gespeichert unter {RESULTS_CSV}")

    candidates = [r for r in results if r["snr"] >= SNR_THRESHOLD]
    print(f"\n--- Kandidaten mit SNR >= {SNR_THRESHOLD} ---")
    if candidates:
        for c in candidates:
            print(f"  {c['star_id']}: SNR={c['snr']:.2f}, P={c['best_period_days']*24:.2f}h")
    else:
        print("  Keine.")

    plot_results(results, candidates)


def plot_results(results: list[dict], candidates: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    results_sorted = sorted(results, key=lambda r: -r["snr"])[:6]
    fig, axes = plt.subplots(len(results_sorted), 2, figsize=(10, 2.3 * len(results_sorted)))
    if len(results_sorted) == 1:
        axes = axes.reshape(1, 2)

    for row_axes, r in zip(axes, results_sorted):
        ax_lc, ax_phase = row_axes
        sub = r["table"]
        t_hours = (sub["mjd"] - sub["mjd"].min()) * 24
        flux_col = r["flux_col"]
        ax_lc.plot(t_hours, sub[flux_col], "o", ms=3)
        ax_lc.set_title(f"{r['star_id']} ({flux_col}), n={r['n_points']}", fontsize=8)
        ax_lc.set_ylabel("Fluss")

        phase = ((sub["mjd"] - r["best_t0"] + 0.5 * r["best_period_days"])
                  % r["best_period_days"]) / r["best_period_days"]
        order = np.argsort(phase)
        is_candidate = r in candidates
        color = "tab:red" if is_candidate else "tab:blue"
        ax_phase.plot(phase.to_numpy()[order], sub[flux_col].to_numpy()[order], "o", ms=3, color=color)
        ax_phase.set_title(f"P={r['best_period_days']*24:.2f}h, SNR={r['snr']:.2f}"
                            + (" (Kandidat)" if is_candidate else ""), fontsize=8)

    axes[-1, 0].set_xlabel("Zeit seit erster Epoche [h]")
    axes[-1, 1].set_xlabel("Phase")
    fig.tight_layout()
    fig.savefig(PREVIEW_PNG, dpi=130)
    plt.close(fig)
    print(f"Plot gespeichert unter {PREVIEW_PNG}")


if __name__ == "__main__":
    main()
