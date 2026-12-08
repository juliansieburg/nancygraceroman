# Nancy Grace Roman Space Telescope -- MAST-Datenpipeline

Eine kleine, saubere Python-Pipeline, um oeffentliche Daten des **Nancy Grace
Roman Space Telescope** (Roman) aus dem **MAST-Archiv** (Barbara A. Mikulski
Archive for Space Telescopes) zu suchen, zu katalogisieren und erste
Vorschaubilder zu erzeugen. Die Mission ist seit dem **8. Dezember 2026**
oeffentlich im MAST-Archiv verfuegbar -- diese Pipeline ist entsprechend ganz
frisch gegen die aktuelle Dokumentation (roman-docs.stsci.edu) entwickelt
worden.

Gedacht als Startpunkt, der spaeter leicht um die Roman-Durchmusterungen ab
dem 1. Januar 2027 (insb. den **Galactic Bulge Time Domain Survey**, GBTDS)
erweitert werden kann.

## Ueberblick

```
src/roman_mast/
  query.py       -- Suche nach Roman-WFI-Beobachtungen in MAST (astroquery)
  download.py    -- Download einzelner, kleiner Datenprodukte (mit 2-GB-Budget-Check)
  visualize.py   -- Oeffnen von Roman-ASDF-Dateien, Metadaten, PNG-Vorschaubild

scripts/
  01_query_catalog.py            -- erzeugt die CSV-Kataloge in data/
  02_download_and_visualize.py   -- laedt ein Beispielprodukt herunter und visualisiert es

data/
  roman_public_bulge_timedomain_observations.csv  -- kuratierter Katalog (im Repo)
  roman_public_observations_full.csv              -- vollstaendiger Katalog (lokal erzeugt, nicht im Repo, ~660.000 Zeilen)
```

## Voraussetzungen

```bash
pip install -r requirements.txt
```

Kein MAST-Account und kein API-Key notwendig fuer die **Suche** nach
oeffentlichen Roman-Beobachtungen (Schritt 1).

Fuer den **Download** einzelner Datenprodukte (Schritt 2) verlangt MAST
einen kostenlosen, persoenlichen API-Token (Erzeugung unter
https://auth.mast.stsci.edu/token, keine Kosten). Der Token wird nicht
im Code oder in Umgebungsvariablen hinterlegt, sondern als
**Network Secret** fuer den Host `mast.stsci.edu` (Header `Authorization`,
Wert `Token <dein-token>`) in den Umgebungseinstellungen eingetragen --
der Netzwerk-Proxy fuegt den Header dann automatisch bei jeder Anfrage an
`mast.stsci.edu` ein. Ohne Token funktioniert nur die Suche (Schritt 1),
nicht der Download.

### Netzwerkzugriff

Diese Pipeline braucht Zugriff auf:

* `mast.stsci.edu` -- MAST-Suche und -Download-API (astroquery.mast)
* `auth.mast.stsci.edu` -- MAST-Token-Verwaltung
* `roman-docs.stsci.edu` -- Roman-Dokumentation (nur fuer Recherche, nicht fuer den Code noetig)
* `archive.stsci.edu` -- von MAST fuer manche Umleitungen genutzt
* `roman-hlpp-arch-stor-l0-ops.s3.us-east-1.amazonaws.com` bis `...-l5-ops...`
  und `roman-hlpp-arch-stor-reference-files-ops.s3.us-east-1.amazonaws.com`
  -- die eigentlichen Roman-Datenprodukte liegen hier; MAST liefert fuer
  jeden Download eine kurzlebige, signierte Umleitung auf einen dieser
  Buckets.

In einer Claude-Code-Cloud-Umgebung muessen diese Hosts im Netzwerk-Allowlist
der Umgebung freigegeben sein (Settings -> Environments).

## Schritt 1: Beobachtungen suchen und katalogisieren

```bash
python scripts/01_query_catalog.py
```

Dies ruft `roman_mast.query.query_roman_observations()` auf, das intern
`astroquery.mast.Observations.query_criteria(obs_collection="ROMAN", ...)`
verwendet -- denselben Mechanismus, den astroquery schon fuer Hubble und
JWST nutzt. Jede Zeile im Ergebnis entspricht einer einzelnen
WFI-Belichtung/einem Datenprodukt mit Spalten wie Ziel, Filter
(`optical_element`), Startzeit, Belichtungszeit, Datenlevel
(`calib_level`) und Datenrechten (`dataRights`).

Das Skript erzeugt zwei CSV-Dateien in `data/`:

1. **`roman_public_observations_full.csv`** -- alle ca. 660.000 oeffentlichen
   Roman-WFI-Beobachtungen (Stand 8.12.2026). Nicht im Git-Repo enthalten
   (zu gross), wird beim Ausfuehren des Skripts lokal neu erzeugt.
2. **`roman_public_bulge_timedomain_observations.csv`** -- eine kuratierte
   Teilmenge, gefiltert auf Beobachtungstitel mit "Crowded Field", "GBTDS"
   oder "Bulge". Das sind die Beobachtungsprogramme, die dem spaeteren
   Galactic Bulge Time Domain Survey am naechsten stehen (siehe Abschnitt
   "Was wurde gefunden" unten). Diese Datei ist klein genug, um im Repo zu
   bleiben.

## Schritt 2: Ein kleines Datenprodukt herunterladen und visualisieren

```bash
python scripts/02_download_and_visualize.py
```

Das Skript:

1. sucht eine kalibrierte Level-2-Aufnahme (`_cal.asdf`),
2. prueft die Dateigroesse (Budget: < 2 GB, typische Einzeldatei ca. 200 MB),
3. laedt sie herunter,
4. oeffnet sie mit `roman_datamodels` (dem offiziellen Paket fuer
   Roman-WFI-ASDF-Dateien),
5. gibt wichtige Metadaten aus (Belichtungszeit, Filter, Detektor, Programm),
6. speichert ein PNG-Vorschaubild mit robuster Helligkeitsskalierung
   (1.-99.-Perzentil-Stretch statt einfachem Min/Max, da WFI-Bilder einzelne
   sehr helle Pixel durch kosmische Strahlung enthalten koennen).

### Hinweis zur Verfuegbarkeit (Stand 8.12.2026, Tag der Veroeffentlichung)

Am Tag der oeffentlichen Freigabe (8.12.2026, vormittags) lieferte die
Roman-Download-API von MAST zunaechst durchgehend `401 Unauthorized`
("Only authorized users can make retrieve product API call") --
unabhaengig vom verwendeten Token, waehrend derselbe Mechanismus fuer
HST einwandfrei funktionierte. Das war ein kurzzeitiger Rollout-Bug auf
MAST-Seite: Am selben Tag, wenige Stunden spaeter, funktionierte der
Download problemlos (inkl. korrekter Weiterleitung auf die signierten
S3-URLs). `roman_mast/download.py` wirft bei einem erneuten Fehlschlag
eine klare `RomanDownloadBlocked`-Fehlermeldung statt stillschweigend zu
scheitern -- sollte das Problem wieder auftreten, einfach spaeter erneut
versuchen.

## Was wurde gefunden

Zum Zeitpunkt der Recherche (8.12.2026) enthaelt MAST bereits ueber 660.000
oeffentliche Roman-WFI-Datenprodukte. Es handelt sich ausschliesslich um
**Commissioning-Daten** (`proposal_type == "COM"`) aus der Inbetriebnahme-
phase der Mission -- der eigentliche wissenschaftliche Regelbetrieb und
insbesondere der Galactic Bulge Time Domain Survey (GBTDS) starten erst zum
1. Januar 2027.

Fuer eine spaetere Suche nach **Exoplaneten per Microlensing** oder
**veraenderlichen Objekten** sind vor allem folgende, schon jetzt
oeffentliche Commissioning-Programme interessant, weil sie methodisch genau
das tun, was der GBTDS spaeter im grossen Stil machen wird (wiederholte
Aufnahmen desselben dichten Sternfelds, um Helligkeitsaenderungen zu
erfassen):

* **CAR-910 "Early GBTDS observations"** -- Vorlaufbeobachtungen fuer den
  eigentlichen GBTDS.
* **CAR-912 "Time series of a second crowded field"** und
  **CAR 166 "Crowded Field Time Series"** -- wiederholte Aufnahmen eines
  dichten Sternfelds, methodisch ein Mini-GBTDS.
* **CAR-916.4 "Kepler mega tile"** -- Beobachtungen im Kepler-Feld, das
  selbst fuer die Suche nach veraenderlichen Sternen und Exoplaneten-Transits
  bekannt ist.

Diese Programme sind in `data/roman_public_bulge_timedomain_observations.csv`
zusammengefasst und der naheliegende Ausgangspunkt, um z.B. Lichtkurven aus
mehreren Level-2-Bildern (`_cal.asdf`) desselben Feldes zu bauen.

### Beispielausgabe von Schritt 2

Metadaten eines mit `scripts/02_download_and_visualize.py` heruntergeladenen
Level-2-Bildes (Detektor WFI11, Programm "CAR-916.4: Kepler mega tile"):

```
exposure_start : 2026-10-09T16:09:35.305
exposure_end   : 2026-10-09T16:10:06.930
optical_element: F146
detector       : WFI11
target_ra      : 288.9496...
target_dec     : 42.2728...
program        : 1087
```

Das erzeugte Vorschaubild (`data/roman_preview.png`) zeigt ein 4088x4088-Pixel-
Sternfeld mit deutlich sichtbaren Beugungsspitzen an hellen Sternen.

## Technischer Hintergrund: Datenformat

Roman liefert seine Daten im **ASDF**-Format (Advanced Scientific Data
Format), dem Nachfolger von FITS, den auch JWST und das Daniel K. Inouye
Solar Telescope verwenden. ASDF speichert binaere Arrays zusammen mit
menschenlesbaren YAML-Metadaten und unterstuetzt Lazy Loading (es muss nicht
die gesamte Datei in den Speicher geladen werden).

Roman-Dateien haben Suffixe, die das Datenlevel kennzeichnen, z.B.:

| Suffix       | Level | Bedeutung                                   |
|--------------|-------|----------------------------------------------|
| `_uncal.asdf`| L1    | Unkalibrierte Detektordaten                  |
| `_cal.asdf`  | L2    | Kalibrierte Rate-Images (fuer die meisten Analysen am relevantesten) |
| `_coadd.asdf`| L3    | Koaddierte Mosaike                           |
| `_cat.parquet`| L4   | Quellkataloge                                |

Zum Oeffnen von `_cal.asdf`/`_uncal.asdf`-Dateien wird das Paket
`roman_datamodels` empfohlen (bietet komfortablen Zugriff per Punktnotation,
z.B. `datamodel.meta.exposure.start_time`).
