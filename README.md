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

Im Ordner [`fotos_teleskop/`](fotos_teleskop/) liegen Aufnahmen, die das
Teleskop **selbst mit seinen Instrumenten gemacht hat** -- echte
NASA/STScI-Release-Bilder aus allen sieben "First Images"-Releases
(Orionnebel, Abell 3128, galaktisches Zentrum, Carina-Nebel-Komplex,
Grosse Magellansche Wolke, Fornax A/NGC 1317, Beta-Carinae-Koronagraf)
sowie eigene, direkt aus den MAST-Rohdaten gerenderte Vorschaubilder.
(Fotos *vom* Teleskop als Hardware -- Bau, Start, Integration -- gehoeren
nicht hierher; eine Bordkamera, die Roman selbst im All zeigt, existiert
laut Recherche nicht.)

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

## Schritt 3: Lichtkurven aus mehreren Epochen bauen (Variabilitaetssuche)

```bash
python scripts/03_build_lightcurves.py
```

Das Skript waehlt 20 Epochen des Feldes **CAR 166 "Crowded Field Time
Series"** (LMC, Detektor WFI01, Zeitspanne 13.18 Tage, zwei Visits:
5 Belichtungen am ersten Tag, 15 weitere 13 Tage spaeter) und baut daraus
echte Helligkeits-Zeitreihen:

1. Laedt **jeweils nur eine** `_cal.asdf`-Datei (~110-200 MB), wertet sie
   sofort aus und loescht sie danach wieder -- das 2-GB-Budget bleibt so
   unabhaengig von der Epochenzahl eingehalten.
2. Findet im ersten Bild per `photutils.DAOStarFinder` bis zu 20 helle
   Referenzsterne und verfolgt sie ueber ihre Himmelsposition (RA/Dec via
   GWCS), nicht ueber feste Pixelkoordinaten.
3. Misst pro Stern und Epoche den Fluss per Apertur-Photometrie
   (`src/roman_mast/photometry.py`) und markiert Messungen als ungueltig
   (NaN), wenn die Apertur SATURATED- oder DO_NOT_USE-Pixel enthaelt
   (`datamodel.dq`), statt einen verfaelschten Wert stillschweigend zu
   melden.
4. Markiert Sterne mit robust signifikanter Streuung (`excess_sigma` ueber
   dem Rauschen) als Variabilitaets-Kandidaten -- eine einfache, transparente
   Heuristik, kein vollwertiger Variabilitaetsindex.

### Ergebnisse (evidenzbasiert, Stand 8.12.2026)

**Erster Versuch -- ein Mess-Artefakt, keine Entdeckung.** Der erste Lauf
markierte alle 20 Referenzsterne als "hoch signifikant variabel"
(`excess_sigma` bis 114, `fractional_rms` bis ~90 %). Das war **keine
echte Variabilitaet**, sondern ein Artefakt der eigenen Methode: Die
hellsten (und damit am ehesten gesaettigten) Sterne wurden bevorzugt als
Referenzsterne ausgewaehlt, und die Apertur-Photometrie summierte zunaechst
stillschweigend nur die gueltigen (nicht-NaN) Pixel. Sobald die gesaettigten
PSF-Kernpixel eines Sterns in manchen Epochen als `DO_NOT_USE` maskiert
waren, brach die gemessene Summe kuenstlich um ca. das Vierfache ein --
das sah wie extreme Variabilitaet aus, war aber reines Masking-Rauschen.
Bestaetigt durch direkten Vergleich der `data`/`dq`-Arrays derselben
Sternposition in einer "hohen" und einer "niedrigen" Epoche.

**Fix und zweiter Lauf.** `photometry.py` wurde angepasst: Referenzsterne
mit gesaettigten Pixeln werden bereits bei der Auswahl verworfen, und jede
Einzelmessung mit SATURATED/DO_NOT_USE-Pixeln in der Apertur wird als NaN
statt als verfaelschter Messwert zurueckgegeben. Ergebnis: Von 400
Messungen (20 Sterne x 20 Epochen) wurden **316 (79 %) als NaN markiert**
-- in diesem dichten LMC-Feld ist praktisch jeder hinreichend helle Stern
in mindestens einem Teil seiner Apertur in den meisten Epochen gesaettigt.
Nur 6 Sterne hatten noch mindestens 5 gueltige Messpunkte (5-17 von 20).

**Kein Nachweis echter Variabilitaet.** Bei allen 6 verbliebenen Sternen
lag `excess_sigma` deutlich unter der Signifikanzschwelle (0.11-0.98,
Schwelle: 4.0) -- die gemessene Streuung ist mit reinem Mess-/Photonrauschen
vertraeglich. Auffaellig ist ein kleiner (~3-5 %), aber **bei allen 6
Sternen gleichgerichteter** Helligkeitsunterschied zwischen den beiden
Visits (Tag 1 vs. Tag 13) -- das ist ein Hinweis auf einen gemeinsamen
Kalibrierungs-/Hintergrundeffekt zwischen den Visits (z.B. Himmelshintergrund
oder Flatfield-Restfehler), nicht auf echte Sternvariabilitaet, da
unabhaengige Sterne nicht synchron "pulsieren" wuerden. Die robuste
MAD-Statistik hat diesen Effekt korrekterweise nicht als Variabilitaet
gewertet, weil er nur eine kleine Minderheit der Messpunkte (die des
ersten Visits) verschiebt.

**Fazit:** Mit dieser einfachen Apertur-Photometrie auf einem einzelnen
Detektor (WFI01) und 20 Epochen ueber 13 Tage gibt es **keine Evidenz fuer
echte veraenderliche Sterne** unter den (wenigen) nicht-gesaettigten,
gut vermessenen Referenzsternen. Das ist ein ehrlicher Nullbefund, kein
Beweis der Abwesenheit von Variabilitaet: Die Stichprobe ist durch die
Saettigungs-Maskierung stark ausgeduennt (nur 6 von 20 Sternen, je 5-17
Punkte), und eine seriöse Suche braeuchte mehr Detektoren/Epochen,
PSF-Photometrie (statt einfacher Apertur-Photometrie) und eine
Faint-End-Stichprobe, die nicht von Saettigung betroffen ist. Ergebnisse:
`data/roman_lightcurves_car166.csv` (alle Messungen),
`data/roman_variable_candidates_car166.csv` (leer -- keine Kandidaten),
`data/roman_lightcurves_preview.png` (Lichtkurven der 6 am besten
vermessenen Sterne).

## Schritt 4: Abgleich mit bekannten veraenderlichen Sternen (Cross-Match)

```bash
python scripts/04_crossmatch_variables.py
```

Bevor man nach neuen Kandidaten sucht, lohnt sich ein Abgleich mit
bereits bekannten veraenderlichen Sternen im selben Feld -- das zeigt,
was eine eigene Suche ueberhaupt erwarten kann, und erlaubt eine
Validierung der eigenen Photometrie an bekannten Objekten statt nur
unbekannte "Kandidaten" zu melden.

**Hinweis:** CDS/VizieR in Strassburg (`vizier.cds.unistra.fr`) hatte am
8.12.2026 einen Sicherheitsvorfall und war nicht erreichbar -- das
Skript nutzt daher den Harvard-Mirror (`vizier.cfa.harvard.edu`),
konfiguriert ueber `~/.config/astropy/astroquery.cfg`.

Das Skript fragt fuer jeden der 18 WFI-Detektoren im CAR-166-Mosaik
(Umkreis 4.5 Bogenminuten um das jeweilige Feldzentrum) folgende
Kataloge ab: MACHO LMC Variables (II/247), EROS-2 LMC periodische
Variable (J/A+A/566/A43), MACHO Bedeckungsveraenderliche
(J/ApJ/663/249) und MACHO RR-Lyrae (J/ApJ/598/597, J/ApJ/542/257).

### Ergebnis

**Alle 18 Detektoren** enthalten reichlich bekannte veraenderliche
Sterne (ca. 34-61 MACHO-Variable, 49-199 EROS-2-periodische Variable,
2-13 Bedeckungsveraenderliche und 6-15 RR-Lyrae-Sterne pro Detektor,
insgesamt 3699 Eintraege, gespeichert in
`data/car166_known_variables.csv`) -- das CAR-166-Feld ist tatsaechlich
ein dicht mit bekannten Variablen besetztes LMC-Gebiet, wie erwartet.

Ein Abgleich der 20 eigenen Referenzsterne aus Schritt 3 (Detektor
WFI01) mit diesen bekannten Objekten (`data/car166_own_star_crossmatch.csv`)
ergab einen Treffer: **`star_id=4` liegt nur 2.6 Bogensekunden von einem
bekannten EROS-2-Objekt entfernt** (EROS-ID `lm0012m22954`, OGLE-Kreuz-ID
`OGLE-LMC-LPV-47118`) -- einem **langperiodischen Veraenderlichen**
(Semi-Regular Variable, sauerstoffreicher AGB-Stern, Periode **240.3
Tage**). Die 2.6" Separation liegt an der Grenze typischer
EROS-Astrometrieunsicherheiten in diesem dichten Feld -- ein plausibler,
aber kein zweifelsfrei bewiesener Match.

Das passt konsistent zu unserem eigenen Nullbefund aus Schritt 3: Bei
240 Tagen Periode ist ueber unsere 13-taegige Basislinie (2 Visits)
praktisch keine messbare Helligkeitsaenderung zu erwarten -- `star_id=4`
zeigte in der eigenen Messung entsprechend auch keine signifikante
Variabilitaet (`excess_sigma=0.31`). Das ist kein Widerspruch, sondern
eine sinnvolle Konsistenzpruefung: Unsere Pipeline unterdrueckt korrekt
falsch-positive Variabilitaet, erkennt aber erwartungsgemaess auch keine
Variabilitaet, deren Periode weit ueber der eigenen Beobachtungsdauer liegt.

## Schritt 5: PSF-Photometrie (Experiment -- nicht erfolgreich)

Naheliegende Idee, um die in Schritt 3 verworfenen 79 % der Messungen zu
retten: statt Apertur-Summen eine **PSF-Anpassung** (`photutils.psf`)
zu verwenden, bei der SATURATED/DO_NOT_USE-Pixel nur maskiert (statt der
ganze Stern verworfen) werden -- die Flussamplitude ergibt sich dann aus
den verbleibenden, gueltigen PSF-Fluegel-Pixeln relativ zu einem
empirischen PSF-Modell (ePSF, gebaut aus isolierten, nicht gesaettigten
Referenzsternen desselben Bildes).

Implementiert in `src/roman_mast/photometry.py`
(`build_effective_psf`, `psf_flux_at_radec`) und an zwei echten
Epochen von WFI01 (CAR 166) getestet.

**Ergebnis: Die Methode ist in diesem Feld nicht stabil genug, um sie zu
nutzen.** Bei den hellsten (am staerksten gesaettigten) Sternen ist die
angepasste Flussamplitude teils **negativ und schwankt um Faktoren von
-17 bis +50** zwischen zwei Epochen nur 5 Stunden auseinander -- physikalisch
unmoeglich. Ueberraschend: Auch bei normal hellen, unproblematischen
Sternen (deutlich unterhalb der Saettigungsgrenze) springt die Flussamplitude
zwischen den zwei Epochen teils um 50-90 %, weit ausserhalb der erwarteten
Photon-Rausch-Grenze (~1 %). Eine `SourceGrouper`-basierte simultane
Mehrstern-Anpassung (der uebliche Fix fuer Crowding in PSF-Photometrie)
aenderte am Ergebnis fuer den getesteten Stern nichts, da sein naechster
Nachbar ausserhalb des Grouping-Radius lag -- das Problem liegt also nicht
(nur) an unmittelbarer Quellen-Ueberlappung.

Wahrscheinliche Ursache: Das ePSF-Modell (Oversampling nur 2x, aus relativ
wenigen isolierten Referenzsternen gebaut) bildet die tatsaechliche,
subpixel-abhaengige PSF-Form von Roman/WFI nicht praezise genug ab, und/oder
die extreme Felddichte (~50.000 detektierte Quellen auf einem 4088x4088-Detektor,
mittlerer Sternabstand nur ~18 Pixel) sorgt fuer leichte Flusskontamination
durch Nachbarn, die eine einfache Einzelstern-PSF-Anpassung nicht korrekt
herausrechnet.

**Fazit:** Dieser Ansatz braucht entweder ein deutlich feineres ePSF-Modell
(hoeheres Oversampling, mehr/bessere Referenzsterne, robuste lokale
Hintergrundschaetzung pro Anpassung) oder echtes simultanes
Multi-Stern-Fitting ueber groessere Gruppenradien -- beides mehr als ein
Nachmittag Arbeit. Die Funktionen bleiben im Code als dokumentierter,
ehrlicher Ausgangspunkt, werden aber **nicht** von
`scripts/03_build_lightcurves.py` verwendet: Die validierte
Apertur-Photometrie aus Schritt 3 bleibt die verlaesslichere Methode fuer
diese Pipeline.

## Schritt 6: Lichtkurven ueber alle 18 WFI-Detektoren

Motivation: Mit nur WFI01 (20 Sterne) blieben nach der
Saettigungs-Maskierung aus Schritt 3 nur 6 Sterne mit genug gueltigen
Punkten fuer einen Signifikanztest -- zu wenig, um ernsthaft nach neuen
Kandidaten zu suchen. Schritt 4 hatte bereits gezeigt, dass in jedem
einzelnen Detektor-Footprint reichlich bekannte veraenderliche Sterne
liegen -- es lohnt sich also, die gleiche, validierte Methode aus
Schritt 3 (Apertur-Photometrie mit Saettigungsmaskierung) auf das ganze
18-Detektor-Mosaik auszuweiten (`scripts/05_build_lightcurves_multidetector.py`).

**Ergebnis des Laufs:**

- 15 von 18 Detektoren lieferten Daten. WFI16, WFI17 und WFI18 scheiterten
  komplett -- fuer **jede** ihrer 20 Epochen lieferte MAST einen
  404-Fehler beim Herunterladen der `_cal.asdf`-Datei. Das betrifft
  offenbar fehlende/nicht oeffentlich abgelegte Datenprodukte fuer diese
  drei Detektoren in diesem Programm, nicht einen transienten
  Netzwerkfehler (das Skript protokolliert das und faehrt mit den
  uebrigen Detektoren fort, statt abzubrechen).
- 6000 Einzelmessungen (15 Detektoren x 20 Sterne x 20 Epochen), davon
  5196 (87 %) wegen SATURATED/DO_NOT_USE-Pixeln als NaN maskiert -- ein
  noch hoeherer Anteil als bei WFI01 allein (79 %), das CAR-166-Feld ist
  insgesamt sehr dicht und die automatische Referenzstern-Auswahl zieht
  bevorzugt helle (und damit saettigungsgefaehrdete) Sterne.
- **Ein** Kandidat ueberschritt die Signifikanzschwelle:
  `wfi02_8` mit `excess_sigma = 8.75`, aber nur 6 von 20 gueltigen
  Punkten.

**Pruefung dieses einen Kandidaten (wichtig, bevor man von einem Fund
spricht):** Die 6 gueltigen Punkte verteilen sich auf zwei getrennte
Beobachtungs-Visits (MJD 61361.68-61361.92 und MJD 61373.99-61374.86,
erkennbar auch an einem Sprung der Pixelposition von x~1610 auf x~242 --
ein anderer Pointing/WCS-Loesung). Innerhalb jedes Visits ist der
Fluss sehr stabil (2,5 % bzw. 4,0 % relative Streuung), zwischen den
beiden Visits springt der mittlere Fluss aber um **37 %** (9671 vs.
6046 DN/s). Das ist exakt das in Schritt 3 beschriebene
Visit-zu-Visit-Systematik-Muster (vermutlich unterschiedliche
Flatfield-/Hintergrundkalibrierung zwischen den Visits), nicht eine
echte Helligkeitsaenderung des Sterns. Ein Abgleich mit dem
Katalog aus Schritt 4 zeigt zudem kein bekanntes veraenderliches Objekt
in der Naehe (naechster Eintrag >150" entfernt).

**Fazit (ehrlich, nicht beschoenigt): Auch mit 18x mehr Sternen liefert
diese Pipeline keinen glaubwuerdigen neuen Veraenderlichen-Kandidaten.**
Der einzige statistisch auffaellige Fall ist mit hoher Wahrscheinlichkeit
derselbe kalibrationsbedingte Visit-Offset, der schon in Schritt 3
beobachtet wurde -- diesmal bei einem anderen Stern auf einem anderen
Detektor, was die Systematik-Hypothese eher staerkt als schwaecht. Die
13-Tage-Zeitbasis mit nur zwei effektiven Epochengruppen (zwei Visits)
reicht fuer die in diesem Feld erwarteten Perioden (Tage bis Monate bei
LPVs, Stunden bis Tage bei Bedeckungsveraenderlichen) ohnehin kaum aus,
um echte Periodizitaet von Kalibrationsartefakten zu unterscheiden.
Fuer eine echte Neuentdeckung braeuchte es: mehr Epochen pro Visit,
eine visit-uebergreifende relative Kalibrierung (z.B. ueber die
bekannten Sterne aus Schritt 4 als Referenz), und/oder eine laengere
Zeitbasis.

Ergebnisdateien: `data/roman_lightcurves_car166_all_detectors.csv`,
`data/roman_variable_candidates_car166_all_detectors.csv`,
`data/roman_lightcurves_all_detectors_preview.png`.

## Schritt 7: Dichtere Zeitabdeckung + Ensemble-Differenzphotometrie

Letzter Versuch, die in Schritt 3/6 gefundene Visit-zu-Visit-
Kalibrierungssystematik direkt anzugehen, statt nur zu dokumentieren,
dass sie existiert: `scripts/06_dense_ensemble_lightcurves.py` samplet
bis zu 75 Epochen pro Visit (statt 1-2 wie zuvor) und rechnet den
gemeinsamen Visit-Offset per Ensemble-Differenzphotometrie heraus
(`roman_mast.photometry.ensemble_detrend` -- jeder Stern wird auf seinen
eigenen Median normiert, der Median ueber alle Sterne desselben Bildes
liefert den Korrekturfaktor pro Epoche).

**Datenverfuegbarkeit war der limitierende Faktor:** Von den geplanten
150 Epochen pro Detektor (WFI01 und WFI02) scheiterten 74 bzw. alle 150
mit 404-Fehlern bei MAST. **WFI02 lieferte dadurch ueberhaupt keine
Daten** (keine einzige Epoche liess sich herunterladen, sodass nie
Referenzsterne bestimmt werden konnten) -- WFI01 lieferte 76 von 150
Epochen.

**Ergebnis fuer WFI01 (76 Epochen, 2 Visits):** 12 Sterne hatten genug
gueltige Punkte (>=5) fuer einen Test. Der hoechste gefundene Wert war
`excess_sigma = 2.51` (roh) bzw. `1.23` (nach Ensemble-Korrektur) --
jeweils fuer `star_id=4`, denselben Stern, der in Schritt 4 mit einem
bekannten 240-Tage-LPV-Veraenderlichen in Verbindung gebracht wurde.
Beides liegt deutlich unter der Signifikanzschwelle von 4.0. Die
Ensemble-Korrektur hat die Streuung fuer die meisten Sterne weiter
reduziert (fuer `star_id=4` von 3.64 % auf 1.81 % fractional RMS) --
ein gutes Zeichen, dass die Methode tatsaechlich einen Teil des
instrumentellen Rauschens entfernt, auch wenn kein Stern in die Naehe
der Signifikanzschwelle kam. Fuer `star_id=4` ist das physikalisch
plausibel: eine ~240-taegige Periode zeigt in einem 13-Tage-Fenster
kaum messbare Aenderung.

**Fazit: Auch mit deutlich dichterer Abtastung und expliziter
Systematik-Korrektur kein Hinweis auf eine neue Variabilitaets-
Entdeckung.** Die Visit-zu-Visit-Differenz fuer `star_id=4` war mit
dieser Methode uebrigens auch kleiner (~4-5 %) als der dramatische
37-%-Sprung, der in Schritt 6 bei `wfi02_8` beobachtet wurde -- ein
Hinweis, dass die Staerke dieser Systematik von Stern zu Stern/Detektor
zu Detektor variiert und nicht pauschal auftritt.

Ergebnisdateien: `data/roman_lightcurves_car166_dense.csv` (roh),
`data/roman_lightcurves_car166_dense_detrended.csv` (nach Ensemble-
Korrektur), `data/roman_variable_candidates_car166_dense_raw.csv` und
`..._detrended.csv` (beide leer -- keine Kandidaten ueber der Schwelle).

## Schritt 8: CAR-910 (Early GBTDS observations) -- Entdeckung: Raster-Scan statt Zeitreihe

Fortsetzung der Auffaelligkeiten-Suche auf einem bisher unerforschten
Feld: CAR-910 ("Early GBTDS observations", galaktische Bulge,
Pilotbeobachtungen fuer den spaeteren Microlensing-Survey GBTDS).

**Struktur:** Die 504 WFI01-Epochen verteilen sich exakt auf 6 Filter
(F062, F184, F213, F106, F129, F158) mit je 84 Epochen, aber jeder
Filter kommt nur **einmal** vor. Die 6 Bloecke gruppieren sich zu zwei
"Farb-Visits" (F062/F184/F213 bei Tag 0, F106/F129/F158 bei Tag ~4.5,
je ~7.3h). Jeder Filterblock selbst deckt 84 Epochen auf nur ~2.4
Stunden ab (~1.7 min Kadenz) -- eine deutlich kuerzere Zeitskala als
bisher untersucht.

**Versuch** (`scripts/08_car910_short_timescale.py`): Apertur-
Photometrie auf einem einzelnen Filterblock (F158) ueber die
Detektoren WFI01, WFI05 und WFI10, um nach schnellen Transienten
(kurzperiodische Bedeckungsveraenderliche, Flares) innerhalb der 2.4h
zu suchen.

**Ergebnis -- eine echte strukturelle Entdeckung statt einer
Variabilitaet:** Von 5020 Messungen waren 4971 (99 %) ungueltig --
deutlich mehr als die 79-87 % Saettigungsausfall bei CAR 166, und aus
einem anderen Grund. Fast jeder Referenzstern ist nur in der
**allerersten** Epoche messbar; ab der zweiten/dritten Epoche liegt
seine Himmelsposition komplett ausserhalb des WCS-Gueltigkeitsbereichs
der jeweiligen Aufnahme (`wcs.invert()` liefert NaN statt einer
Pixelposition) -- keine Saettigung, sondern "Stern nicht mehr im
Bild". Ein direkter Abgleich der Katalog-Pointing-Koordinaten
(`s_ra`/`s_dec`) bestaetigt die Ursache: **Dieser Filterblock ist kein
stehendes Feld, sondern ein Raster-/Mosaik-Scan.** Die Pointing-
Position aendert sich bei fast jeder der 84 Aufnahmen (Median ~237
Bogensekunden Schwenk alle ~100 Sekunden, insgesamt ueber ~3.84° RA x
3.26° Dec der Bulge verteilt, mit 24 Richtungswechseln -- ein Zickzack-
/Boustrophedon-Muster, typisch fuer eine Flaechen-Kartierung).

**Fazit:** CAR-910 (zumindest dieser F158-Block, vermutlich alle 6
Filterbloecke) ist eine fruehe **Flaechen-Kartierung/Pointing-
Kalibrierung der GBTDS-Bulge-Region**, keine Zeitreihen-Beobachtung
eines einzelnen Feldes wie CAR 166. Eine Lichtkurve einzelner Sterne
ist aus diesen Daten grundsaetzlich nicht moeglich -- nicht wegen
MAST-Datenluecken (wie bei CAR-912/CAR-167), sondern weil das Programm
selbst methodisch anders angelegt ist als urspruenglich angenommen.
0 Kandidaten gemeldet (`data/roman_variable_candidates_car910_f158_short.csv`),
aber konsequent leer, weil fast keine Sterne genug gueltige Punkte fuer
einen Test hatten -- kein Nullbefund zu Variabilitaet, sondern ein
struktureller Befund zum Programm selbst.

Ergebnisdateien: `data/roman_lightcurves_car910_f158_short.csv`,
`data/roman_variable_candidates_car910_f158_short.csv` (leer).

## Schritt 9: Box-Least-Squares-Suche nach Bedeckungen/Transits (CAR 166)

Alle bisherigen Variabilitaets-Checks (Schritt 3, 6, 7) nutzen eine
MAD-basierte `excess_sigma`-Statistik, die auf insgesamt erhoehte
Streuung reagiert -- eine kurze, periodische Verdunkelung (Bedeckungs-
veraenderlicher, Transit) kann darin untergehen, wenn sie von vielen
"normalen" Punkten verduennt wird. Box-Least-Squares (`astropy.
timeseries.BoxLeastSquares`, die Standardmethode fuer Kepler/TESS-
Transitsuchen) ist gezielt auf kastenfoermige, periodische
Verdunkelungen ausgelegt.

Datenbasis: die bereits in Schritt 7 heruntergeladene, dichte
CAR-166-Lichtkurve (WFI01, 76 Epochen, 2 Visits) -- kein neuer
MAST-Download noetig. Getestet wurden alle Sterne mit >=15 gueltigen
Punkten (bevorzugt die Ensemble-detrendete Flussreihe), Periodenbereich
0.06-0.45 Tage (nur innerhalb eines Visits robust pruefbar, siehe
Einschraenkung unten).

**Ergebnis: Keine Kandidaten.** 5 Sterne (`wfi01_4`, `wfi01_7`,
`wfi01_10`, `wfi01_16`, `wfi01_17`) hatten genug Punkte fuer einen
BLS-Test. Kein Stern erreichte die SNR-Schwelle von 7.0 (hoechster Wert:
4.05 bei `wfi01_7`). **Auffaellig, aber kein echtes Signal:** 4 der 5
Sterne konvergierten auf eine fast identische "beste" Periode
(1.44-1.48h) bei einer Transitdauer, die exakt am oberen Rand des
getesteten Dauer-Gitters (1.32h) lag -- ein klassisches Warnzeichen,
dass BLS hier nicht ein echtes astrophysikalisches Signal findet,
sondern an die Grenze des Suchgitters stoesst. Die phasengefalteten
Lichtkurven (`data/roman_bls_preview.png`) zeigen bei keinem der 5
Sterne eine erkennbare kastenfoermige Verdunkelung, nur Streuung. Die
gemeinsame Periode (~1.44h) liegt zudem nahe 5x der Median-Kadenz im
dichter abgetasteten zweiten Visit (~17-18 min) -- ein bekanntes
Alias-Artefakt von Box-Least-Squares auf unregelmaessig abgetasteten
Daten mit regelmaessigen Teilabschnitten, keine echte Periodizitaet.

**Einschraenkung:** Mit nur zwei kurzen, 12 Tage getrennten Visits sind
nur Perioden robust pruefbar, die mehrere Zyklen innerhalb eines
einzelnen Visits zeigen (<0.45 Tage) -- laengere Perioden (typische
Bedeckungsveraenderliche: Stunden bis Tage; die bekannten LPVs in
diesem Feld: Monate) sind mit dieser Datenbasis nicht zugaenglich.

**Fazit:** Auch mit einer dedizierten Transit-/Bedeckungssuche (statt
der bisherigen MAD-Statistik) kein Hinweis auf periodische
Helligkeitsaenderungen in den getesteten Sternen -- konsistent mit
allen bisherigen Nullbefunden in diesem Feld. Methodische Lehre fuer
kuenftige BLS-Anwendungen auf Roman-Daten: Bei kleinen, unregelmaessig
abgetasteten Stichproben muss das Dauer-Gitter deutlich kleiner als
die kuerzeste getestete Periode bleiben und "beste" Perioden nahe
kleinen ganzzahligen Vielfachen der Abtastkadenz sind mit besonderer
Vorsicht zu behandeln.

Ergebnisdateien: `data/roman_bls_candidates_car166.csv`,
`data/roman_bls_preview.png`.

## Schritt 10: Suche nach bewegten Objekten (Asteroiden/TNOs) in CAR 166

Anlass: Eine virale Social-Media-Behauptung, ein LLM habe automatisiert
128 unkatalogisierte bewegte Objekte (30 davon neue TNO-Kandidaten bis
68 AU) in oeffentlichen Roman-Daten gefunden, mit "0 Falsch-Treffern"
in 44 Minuten. Das wurde seriös nachgestellt -- mit der gleichen
Grundidee, aber auf den eigenen, schon erschlossenen CAR-166-Daten und
mit ehrlicher Bewertung des Ergebnisses.

**Methode** (`scripts/10_moving_object_search.py`): Volle
Quellendetektion (`detect_all_sources`, nicht nur die hellsten Sterne)
in 12 Epochen von CAR 166 WFI01, Visit 2 (21.2h Basislinie -- die
laengste verfuegbare innerhalb einer Nacht). Epoche 1 dient als
"stehendes Feld"-Referenz; jede folgende Epoche wird dagegen gematcht
(Toleranz 1.5"), nicht gematchte Quellen sind Kandidaten. Kandidaten
werden ueber Epochen zu Tracks verkettet und nur akzeptiert, wenn sie
**mindestens 4 Epochen** umfassen und sich mit einer **linearen**
RA(t)/Dec(t)-Bewegung mit kleinem Residuum (<1") beschreiben lassen --
noetig, weil dieses LMC-Feld selbst bei sehr hoher Detektionsschwelle
(80 sigma) noch **~8000 Quellen pro Bild** enthaelt; eine einzelne
unmatched Quelle allein waere in diesem Gedraenge bedeutungslos.

**Ergebnis: 935 Roh-Tracks, davon 20 mit linearer Bewegung -- aber
keiner ein glaubwuerdiger Asteroiden-/TNO-Kandidat.** Drei
unabhaengige Gruende dagegen:

1. **Physikalisch unplausible Entfernungen.** Die gemessenen
   Winkelgeschwindigkeiten (0.09-0.86 "/h) ergeben ueber die grobe
   Parallaxen-Faustregel fuer Objekte in Opposition (~3276/[rate in
   "/Tag] AU) implizierte heliozentrische Entfernungen von **159 bis
   1470 AU** -- der am weitesten bekannte TNO (Farfarout) liegt bei
   ~132 AU. 20 gleichzeitige reale Objekte jenseits dieser Grenze
   waeren mit allem bekannten Wissen ueber die Population des aeusseren
   Sonnensystems unvereinbar.
2. **Gemeinsamer Ursprung statt unabhaengiger Bewegungen.** Alle 20
   Tracks liegen im selben, kleinen Himmelsausschnitt (dem WFI01-
   Footprint) und haben aehnliche, sehr kleine Geschwindigkeiten --
   das Muster einer gemeinsamen, leichten Astrometrie-/WCS-
   Verschiebung zwischen einzelnen Aufnahmegruppen innerhalb des
   21h-Visits (3 erkennbare Untergruppen in den Beobachtungs-IDs),
   nicht 20 unabhaengiger Himmelskoerper.
3. **Extreme Felddichte als Fehlerquelle.** Selbst nach Filterung
   bleibt die Grundgesamtheit (ueber 1000 "Kandidaten" pro Einzelepoche
   vor der Verkettung) so hoch, dass zufaellige Verkettungen zufaellig
   linear erscheinender, aber tatsaechlich unabhaengiger Quellen in
   diesem dichten Feld nicht auszuschliessen sind.

**Fazit: Keine Bestaetigung bewegter Solar-System-Objekte in diesem
Datensatz -- weder die behaupteten 128 Objekte noch irgendeine kleinere
Zahl.** Die urspruengliche virale Behauptung (128 Funde, 0 Falsch-
Treffer, automatisiert in 44 Minuten) laesst sich mit dieser seriösen
Nachstellung nicht stuetzen; sie uebersieht vermutlich genau die hier
sichtbaren Fallstricke (Felddichte, Astrometrie-Systematik, fehlende
Entfernungs-Plausibilitaetspruefung). Eine echte Bestaetigung wuerde
ohnehin eine Mehrfach-Nacht-Verknuepfung und einen Abgleich mit
JPL-Horizons-/Minor-Planet-Center-Ephemeriden brauchen -- hier nicht
versucht, da `ssd.jpl.nasa.gov`/`minorplanetcenter.net` nicht im
Netzwerk-Allowlist dieser Umgebung freigegeben sind.

Ergebnisdatei: `data/roman_moving_object_candidates_car166.csv`.

## Schritt 11: Bewegte Objekte nahe der Ekliptik (Programm 1083)

```bash
python scripts/11_extract_p1083.py wfi01        # Quellenkataloge (98 Bilder)
python scripts/12_link_p1083.py wfi01           # Spuren + Kontrollen
python scripts/13_verify_p1083.py wfi01         # Doppelungen, Bildstapel
python scripts/14_crossmatch_p1083.py wfi01     # Abgleich mit JPL SB-Ident
python scripts/15_forced_check_p1083.py wfi01   # Nachmessung je Filter
python scripts/16_slow_candidate_p1083.py       # Differenzbilder zu Nr. 13
bash scripts/17_run_all_detectors_p1083.sh      # Schritte 11-15, Detektoren 2-18
python scripts/18_distance_p1083.py             # Astrometrie und Entfernung
python scripts/19_check_itf_p1083.py itf.txt.gz # Abgleich mit MPC-Einzelmeldungen
python scripts/20_curvature_null_test_p1083.py  # Gegenprobe an Sternen
python scripts/21_magnitude_p1083.py            # Helligkeiten der fernen Objekte
python scripts/22_summary_p1083.py              # Zusammenfassung aller Detektoren
python scripts/23_contact_sheet_p1083.py        # Bildtafel der fernen Objekte
python scripts/24_mpc_report_p1083.py           # ADES-Meldedateien (verschickt nichts)
```

Braucht zusaetzlich Netzzugriff auf `ssd-api.jpl.nasa.gov` und
`minorplanetcenter.net`. Skript 14 nutzt
fest die Roman-Bahndaten vom 30. September 2026, Skript 16 ist auf Objekt
13 dieses Laufs zugeschnitten. Ergebnisse, Einstufung und Einschraenkungen
stehen in `ergebnisse.md`, Abschnitte 10 und 11.

## Schritt 12: Zeitreihen am Kugelsternhaufen M13 (CAR-912)

```bash
# Bilderliste einmal erzeugen (MAST, ohne Anmeldung)
python -c 'from astroquery.mast import Observations as O
t = O.query_criteria(obs_collection="ROMAN", proposal_id="1055").to_pandas()
t[t.obs_id.str.match(r"^r\d{19}_\d{4}_wfi\d\d_f146$")].to_csv("car912_frames.csv", index=False)'

python scripts/25_extract_car912.py car912_frames.csv   # Lichtkurven, alle Detektoren
python scripts/26_search_car912.py                      # Perioden, Senken, Ausbrueche
python scripts/27_candidates_car912.py                  # Treffer und Katalogabgleich
python scripts/28_followup_car912.py car912_frames.csv 9 26  # Gegenprobe mit allen Bildern
python scripts/29_figure_car912.py                      # Uebersichtsbild
python scripts/30_vsx_report.py                         # Perioden, Epochen, Phasenbilder
python scripts/31_pdf_report.py                         # entdeckungen.pdf mit Bildern
```

Skript 25 laedt je Bild die Messwerte aus dem oeffentlichen S3-Speicher und
braucht entsprechend viel Zeit und Bandbreite. Ergebnisse und
Einschraenkungen stehen in `ergebnisse.md`, Abschnitt 12.

## Schritt 13: 48-Stunden-Zeitreihe in Carina (Programm 1098)

```bash
python -c 'from astroquery.mast import Observations as O
t = O.query_criteria(obs_collection="ROMAN", proposal_id="1098").to_pandas()
t = t[t.obs_id.str.match(r"^r\d{19}_\d{4}_wfi\d\d_f129$") & (abs(t.s_ra - 136.2) < 2)]
t.to_csv("p1098_frames.csv", index=False)'

python scripts/32_extract_p1098.py p1098_frames.csv  # Lichtkurven (Abruf ueber MAST)
python scripts/33_search_p1098.py                     # Perioden, Senken, Ausbrueche
python scripts/34_candidates_p1098.py                 # Treffer und Katalogabgleich
python scripts/35_followup_p1098.py 104 43            # Gegenprobe am Bild (Nummern)
python scripts/36_summary_p1098.py                    # Einordnung und Uebersichtsbild
python scripts/37_catalogs_p1098.py                   # Abgleich mit VSX und Gaia DR3
```

Skript 36 braucht die Gegenprobe (35) nicht als Eingabe, die Einordnung darin
beruht aber auf ihr. Ergebnisse: `ergebnisse.md`, Abschnitt 13.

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
