#!/usr/bin/env python3
"""Gefundene Objekte mit bekannten Kleinkoerpern abgleichen (JPL SB-Ident).

Beobachterposition ist Roman selbst (Bahndaten aus dem Dateikopf), nicht die
Erde: bei rund 1,5 Mio. km Abstand waere die Parallaxe sonst viel zu gross.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
DET = sys.argv[1] if len(sys.argv) > 1 else "wfi01"
OBJECTS = ROOT / "data" / f"roman_p1083_objects_{DET}.csv"
OUT = ROOT / "data" / f"roman_p1083_crossmatch_{DET}.csv"
KNOWN = ROOT / "data" / f"roman_p1083_known_in_field_{DET}.csv"

# meta.ephemeris aus r0108301002001001001_0023 (BCRS, km und km/s).
EPH_MJD = 61313.92222222222
EPH_POS = np.array([149701242.0254782, 16674302.596760586, 7030212.01967738])
EPH_VEL = np.array([-4.1376665070688405, 27.068202533272647, 11.76089204021763])
MATCH_ARCSEC = 15.0


def observer(mjd: float) -> str:
    pos, vel = get_body_barycentric_posvel("earth", Time(mjd, format="mjd", scale="utc"))
    r = EPH_POS + EPH_VEL * (mjd - EPH_MJD) * 86400 - pos.xyz.to_value(u.km)
    v = EPH_VEL - vel.xyz.to_value(u.km / u.s)
    return ",".join(f"{q:.6e}" for q in (*r, *v))


def hms(value: float, ra: bool) -> str:
    sign = "" if value >= 0 else "M"
    v = abs(value) / (15 if ra else 1)
    d = int(v)
    m = int((v - d) * 60)
    s = ((v - d) * 60 - m) * 60
    return f"{sign}{d:02d}-{m:02d}-{s:05.2f}"


def ident(mjd: float, ra: float, dec: float, half_deg: float) -> pd.DataFrame:
    params = {
        "xobs": observer(mjd),
        "obs-time": Time(mjd, format="mjd", scale="utc").strftime("%Y-%m-%d_%H:%M:%S"),
        "fov-ra-center": hms(ra, True),
        "fov-dec-center": hms(dec, False),
        "fov-ra-hwidth": f"{half_deg:.4f}",
        "fov-dec-hwidth": f"{half_deg:.4f}",
        "two-pass": "true",
        "suppress-first-pass": "true",
        "req-elem": "false",
    }
    url = "https://ssd-api.jpl.nasa.gov/sb_ident.api?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=600) as response:
        payload = json.load(response)
    time.sleep(1)
    return pd.DataFrame(payload.get("data_second_pass", []), columns=payload.get("fields_second"))


def coords(found: pd.DataFrame) -> SkyCoord:
    ra = found["Astrometric RA (hh:mm:ss)"]
    dec = found["Astrometric Dec (dd mm'ss\")"].str.replace(r"[^0-9.+\- ]", " ", regex=True)
    return SkyCoord(ra, dec, unit=(u.hourangle, u.deg))


def main() -> None:
    objects = pd.read_csv(OBJECTS)
    # Eine Feldabfrage; bekannte Objekte mit ihren Raten auf die Spurzeiten fortschreiben
    # (ueber hoechstens einige Stunden praktisch linear).
    ra_c, dec_c = objects.ra_mid.median(), objects.dec_mid.median()
    field = ident(EPH_MJD, ra_c, dec_c, 0.15)
    field.to_csv(KNOWN, index=False)
    pos = coords(field)
    ra_rate = field['RA rate ("/h)'].astype(float).to_numpy()
    dec_rate = field['Dec rate ("/h)'].astype(float).to_numpy()
    print(f"Bekannte Kleinkoerper im 0,3 x 0,3 Grad Feld: {len(field)}")

    rows = []
    for o in objects.itertuples():
        hours = (o.mjd_mid - EPH_MJD) * 24
        dra = (o.ra_mid - pos.ra.deg) * np.cos(np.radians(o.dec_mid)) * 3600 - ra_rate * hours
        ddec = (o.dec_mid - pos.dec.deg) * 3600 - dec_rate * hours
        sep = np.hypot(dra, ddec)
        i = int(np.argmin(sep))
        row = {"object": o.object, "nearest_known_arcsec": round(float(sep[i]), 2),
               "known_name": "", "vmag": "", "known_speed": np.nan, "known_pa": np.nan}
        speed = np.hypot(ra_rate[i], dec_rate[i])
        pa = np.degrees(np.arctan2(ra_rate[i], dec_rate[i])) % 360
        if sep[i] <= MATCH_ARCSEC and abs(speed - o.speed_arcsec_per_hour) < 1.0:
            row.update(known_name=field["Object name"].iloc[i].strip(),
                       vmag=field["Visual magnitude (V)"].iloc[i], known_speed=speed, known_pa=pa)
        rows.append(row)
    table = objects.merge(pd.DataFrame(rows), on="object")
    table.to_csv(OUT, index=False)
    cols = ["object", "n", "filters", "speed_arcsec_per_hour", "pa_deg", "stack_snr", "flux_median",
            "known_name", "vmag", "known_speed", "known_pa", "nearest_known_arcsec"]
    print(table[cols].round(2).to_string(index=False))
    found = set(table.known_name) - {""}
    print("Bekannte Objekte wiedergefunden:", len(found))
    missing = field[~field["Object name"].str.strip().isin(found)]
    print("Im Feld bekannt, aber ohne Spur:")
    print(missing.to_string(index=False))


if __name__ == "__main__":
    main()
