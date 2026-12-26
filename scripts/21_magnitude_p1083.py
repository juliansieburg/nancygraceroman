#!/usr/bin/env python3
"""Scheinbare AB-Helligkeit von Objekt 13 (WFI01) je Filter. Braucht den
Zwischenspeicher aus 18_distance_p1083.py; laedt je Filter ein Bild (fuer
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
objects, setup, results = pickle.load(open(work/"astrometry_cache_wfi01_13_0_2_7_9.pkl","rb"))
yy, xx = np.mgrid[-40:41, -40:41]
def aper(img, cx, cy, r, inner=18, outer=28):
    h = img.shape[0]//2; y, x = np.mgrid[-h:h+1, -h:h+1]; d = np.hypot(x-cx, y-cy)
    bg = np.nanmedian(img[(d>inner)&(d<outer)]); return np.nansum(img[d<=r]-bg)
for filt, obs in (("F146","r0108301001001001001_0022_wfi01_f146"),("F106","r0108301002001001001_0010_wfi01_f106"),("F158","r0108301003001001001_0010_wfi01_f158")):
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
    have=[r for r in results if r["filt"]==filt and 13 in r]
    def on_sky(r, corner):
        im = sh(np.nan_to_num(r[13]["cut"]), (-r[13]["shift"][1], -r[13]["shift"][0]), order=3)
        out = np.full(im.shape, np.nan, np.float32); n = 81
        dx, dy = r[13]["corner"][0]-corner[0], r[13]["corner"][1]-corner[1]
        out[max(0,dy):min(n,n+dy), max(0,dx):min(n,n+dx)] = im[max(0,-dy):min(n,n-dy), max(0,-dx):min(n,n-dx)]
        return out
    stack, raw = [], []
    for r in have:
        c=r[13]
        raw.append(sh(np.nan_to_num(c["cut"]), (-c["pred"][1], -c["pred"][0]), order=3))
        if filt!="F146":
            tmpl=np.nanmedian([on_sky(o, c["corner"]) for o in have], axis=0)
            diff=np.nan_to_num(c["cut"]-sh(np.nan_to_num(tmpl),(c["shift"][1],c["shift"][0]),order=3))
            stack.append(sh(diff, (-c["pred"][1], -c["pred"][0]), order=3))
    stack = stack or raw
    med=np.median(stack,axis=0)
    flux=aper(med,0,0,4,8,14)*apcor
    jy=flux*conv*area*1e6
    print(f"{filt}: Einheit '{unit}', Bilder {len(stack)}, Aperturkorrektur {apcor:.3f} (bis r=15 px), Fluss {jy*1e9:.1f} nJy, AB = {-2.5*np.log10(jy/3631):.2f}")
    del dm; os.remove(path)
