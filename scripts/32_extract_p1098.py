#!/usr/bin/env python3
"""Lichtkurven fuer die 48-h-Zeitserie in Carina (Programm 1098, F129).

254 Aufnahmen derselben Stelle (je 285 s, Parallelbeobachtung zum Koronagraphen),
alle 18 Detektoren. Gemessen wird wie in 25_extract_car912.py, aber mit jedem
Bild. Die Dateien liegen noch nicht im oeffentlichen Speicher und werden ueber
MAST geholt (signierte Adresse; den Zugang setzt die Umgebung).

Aufruf: python scripts/32_extract_p1098.py <frames.csv> [detektor ...]
Ergebnis: downloads/p1098/b1_<detektor>.npz (+ _ref.npy)
"""
import importlib.util
import sys
import time
import traceback
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ex", Path(__file__).with_name("25_extract_car912.py"))
ex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ex)
ex.WORK = ROOT / "downloads" / "p1098"
ex.STEP = 1
API = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:ROMAN/product/"


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def address(obs_id: str) -> str:
    """Kurzlebige Speicheradresse der Datei, die MAST als Umleitung nennt."""
    opener = urllib.request.build_opener(NoRedirect)
    for attempt in range(6):
        try:
            opener.open(f"{API}{obs_id}_cal.asdf", timeout=120)
            raise RuntimeError("keine Umleitung")
        except urllib.error.HTTPError as err:
            if err.code in (301, 302, 303, 307) and err.headers.get("Location"):
                # Der Standard-Port im Rechnernamen wuerde die Signatur brechen
                return err.headers["Location"].replace(".amazonaws.com:443/", ".amazonaws.com/")
            if attempt == 5:
                raise
        except Exception:  # noqa: BLE001
            if attempt == 5:
                raise
        time.sleep(4 * (attempt + 1))


def fetch(obs_id: str, with_dq: bool = False):
    """Wie ex.fetch; bei Fehlern mit frischer Adresse erneut (einzelne 403 kommen vor)."""
    for attempt in range(4):
        try:
            return fetch_once(obs_id, with_dq)
        except Exception:  # noqa: BLE001
            if attempt == 3:
                raise
            time.sleep(10 * (attempt + 1))


def fetch_once(obs_id: str, with_dq: bool):
    url = address(obs_id)
    tail = ex.get(url, "-1500")
    index = [int(x) for x in ex.re.findall(rb"- (\d+)", tail[tail.rfind(b"#ASDF BLOCK INDEX"):])]
    size = ex.SIDE * ex.SIDE * 4
    data = np.frombuffer(ex.decode(ex.get(url, f"{index[9]}-{index[10] - 1}"), size), "<f4").reshape(ex.SIDE, ex.SIDE)
    if not with_dq:
        return data
    dq = np.frombuffer(ex.decode(ex.get(url, f"{index[10]}-{index[11] - 1}"), size), "<u4").reshape(ex.SIDE, ex.SIDE)
    return data, dq


def sky_coordinates(obs_id, x, y):
    with ex.tempfile.TemporaryDirectory(dir=ex.WORK) as tmp:
        path = Path(tmp) / "wcs.asdf"
        path.write_bytes(ex.get(address(obs_id)))
        with ex.asdf.open(path, memmap=False) as af:
            ra, dec = af["roman"]["meta"]["wcs"](x, y)
    return np.asarray(ra, float), np.asarray(dec, float)


ex.fetch, ex.sky_coordinates = fetch, sky_coordinates


def main() -> None:
    frames = pd.read_csv(sys.argv[1])
    frames["det"] = frames.obs_id.str.extract(r"_(wfi\d\d)_")[0]
    frames["block"] = 1
    ex.WORK.mkdir(parents=True, exist_ok=True)
    for det in sys.argv[2:] or [f"wfi{d:02d}" for d in range(1, 19)]:
        try:
            ex.run(frames, 1, det)
        except Exception as exc:  # noqa: BLE001
            print(f"{det}: FEHLER {type(exc).__name__}: {str(exc)[:200]}", flush=True)
            traceback.print_exc()


if __name__ == "__main__":
    main()
