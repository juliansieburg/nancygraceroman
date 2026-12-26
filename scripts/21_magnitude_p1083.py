#!/usr/bin/env python3
"""Scheinbare AB-Helligkeit (F158) aller vermessenen fernen Objekte. Braucht den
Zwischenspeicher aus 18_distance_p1083.py; laedt je Detektor ein Bild (fuer
Flusskalibration und Aperturkorrektur)."""
import os, sys, pickle, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from pathlib import Path
from scipy.ndimage import shift as sh
sys.path.insert(0, "src")
from astroquery.mast import MastMissions
from roman_mast.visualize import open_roman_asdf
work = Path("downloads/p1083")


def aper(img, cx, cy, r, inner=18, outer=28):
    h = img.shape[0] // 2
    y, x = np.mgrid[-h:h+1, -h:h+1]
    d = np.hypot(x - cx, y - cy)
    bg = np.nanmedian(img[(d > inner) & (d < outer)])
    return np.nansum(img[d <= r] - bg)


rows = []
dist = {p.stem[-5:]: pd.read_csv(p) for p in Path("data").glob("roman_p1083_distance_fit_wfi??.csv")}
for cache in sorted(work.glob("astrometry_cache_wfi*.pkl")):
    det = cache.name.split("_")[2]
    if det not in dist:  # keine messbare Position
        continue
    objects, setup, results = pickle.load(open(cache, "rb"))
    d = dist[det]
    wanted = [n for n in setup if n in set(d[d.name.isna() & (d.dist_au > 15)].object)]
    if not wanted:
        continue
    obs = next(f.stem for f in sorted(work.glob(f"r0108301003*_{det}_f158.csv")))
    filt = "F158"
    path = work/f"mag_{obs}_cal.asdf"
    MastMissions(mission="roman").download_file(f"{obs}_cal.asdf", local_path=str(path))
    dm = open_roman_asdf(path)
    unit = str(getattr(dm.data, "unit", None) or "")
    ph = dm.meta.photometry
    conv, area = float(ph["conversion_megajanskys"]), float(ph["pixel_area"])
    data = np.array(dm.data, np.float32); data -= np.nanmedian(data)
    cat = pd.read_csv(work/f"{obs}_cal.csv".replace("_cal.csv",".csv"))
    st = cat[(cat.elongation<1.15)&(cat.peak<np.quantile(cat.peak,0.99))&cat.x.between(60,4020)&cat.y.between(60,4020)].nlargest(200,"flux")
    ratios=[]
    for x,y in st[["x","y"]].to_numpy():
        i,j=int(round(x)),int(round(y)); c=data[j-30:j+31,i-30:i+31]
        small, big = aper(c,x-i,y-j,4), aper(c,x-i,y-j,15)
        if small>0 and 1 < big/small < 2: ratios.append(big/small)
    apcor=float(np.median(ratios))
    for num in wanted:
        have=[r for r in results if r["filt"]==filt and num in r]
        def on_sky(r, corner):
            im = sh(np.nan_to_num(r[num]["cut"]), (-r[num]["shift"][1], -r[num]["shift"][0]), order=3)
            out = np.full(im.shape, np.nan, np.float32); n = 81
            dx, dy = r[num]["corner"][0]-corner[0], r[num]["corner"][1]-corner[1]
            out[max(0,dy):min(n,n+dy), max(0,dx):min(n,n+dx)] = im[max(0,-dy):min(n,n-dy), max(0,-dx):min(n,n-dx)]
            return out
        stack, raw = [], []
        for r in have:
            c=r[num]
            raw.append(sh(np.nan_to_num(c["cut"]), (-c["pred"][1], -c["pred"][0]), order=3))
            if filt!="F146":
                tmpl=np.nanmedian([on_sky(o, c["corner"]) for o in have], axis=0)
                diff=np.nan_to_num(c["cut"]-sh(np.nan_to_num(tmpl),(c["shift"][1],c["shift"][0]),order=3))
                stack.append(sh(diff, (-c["pred"][1], -c["pred"][0]), order=3))
        stack = stack or raw
        med=np.median(stack,axis=0)
        flux=aper(med,0,0,4,8,14)*apcor
        jy=flux*conv*area*1e6
        row = d[d.object == num].iloc[0]
        ab = -2.5*np.log10(jy/3631)
        rows.append({"detektor": det, "object": num, "ab_f158": ab, "dist_au": row.dist_au,
                     "lo": row.jackknife_lo, "hi": row.jackknife_hi})
    del dm; os.remove(path)
table = pd.DataFrame(rows)
table.to_csv("data/roman_p1083_distant_objects.csv", index=False)
print(table.round(2).to_string(index=False))
