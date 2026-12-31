#!/usr/bin/env python3
"""Auffaelligkeiten in der 48-h-Zeitserie (nach 32_extract_p1098.py).

Gleiche Verfahren wie 26_search_car912.py, mit feinerem Frequenzraster
(Perioden 20 min bis 40 h) und zusaetzlich 4 h langen Einbruechen.

Aufruf: python scripts/33_search_p1098.py
Ergebnis: downloads/p1098/stats.csv, inject.csv
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("search", Path(__file__).with_name("26_search_car912.py"))
search = importlib.util.module_from_spec(spec)
spec.loader.exec_module(search)
search.WORK = ROOT / "downloads" / "p1098"
search.FREQS = np.arange(0.6, 72.0, 0.05)  # pro Tag
search.DURATIONS_H = (0.4, 0.7, 1.1, 1.8, 2.8, 4.0)

if __name__ == "__main__":
    search.main()
    inj = pd.read_csv(search.WORK / "inject.csv")
    inj["streuung"] = pd.cut(inj.sigma, [0, 0.004, 0.006, 0.011, 0.02, 0.05],
                             labels=["<0,4%", "0,4-0,6%", "0,6-1,1%", "1,1-2%", "2-5%"])
    print(inj.groupby(["depth", "streuung"], observed=True).found.mean().unstack().round(2))
