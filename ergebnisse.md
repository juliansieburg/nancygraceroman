# Ergebnisse der Forschung

Zusammenfassung aller bisherigen Untersuchungen in diesem Projekt, in
chronologischer Reihenfolge. Fuer Details, Code und exakte Zahlen siehe
die jeweiligen README-Abschnitte und Skripte -- hier steht nur, **was
am Ende tatsaechlich herauskam**, ehrlich und ohne Beschoenigung.

**Kurzfassung:** Trotz systematischer Suche ueber mehrere Felder,
Methoden und Zeitskalen wurde **kein neuer, glaubwuerdiger
veraenderlicher Stern entdeckt**. Alle auffaelligen Signale liessen
sich auf bekannte Mess-Artefakte (Saettigung, Visit-zu-Visit-
Kalibrierung) zurueckfuehren. Das ist ein ehrlicher Nullbefund, kein
Fehlschlag der Methode -- die Pipeline funktioniert nachweislich
korrekt (sie erkennt einen bekannten 240-Tage-Veraenderlichen konsistent
als *nicht* variabel innerhalb einer zu kurzen Basislinie) und die
Grenzen jedes Ansatzes sind dokumentiert. Eine echte strukturelle
Entdeckung gab es aber doch: CAR-910 (siehe Punkt 7) ist entgegen der
urspruenglichen Annahme kein Monitoring-Programm, sondern ein
Raster-/Mosaik-Scan der galaktischen Bulge.

## 1. Erste Lichtkurven auf CAR 166 (WFI01, 20 Epochen, 13 Tage)

- **Erster Versuch zeigte ein Mess-Artefakt, keine echte Variabilitaet:**
  Alle 20 Referenzsterne erschienen als "hoch variabel", weil gesaettigte
  Pixel in manchen Epochen stillschweigend aus der Apertursumme fielen.
  Nach Korrektur (Saettigungsmaskierung als NaN statt falscher Zahl)
  blieben nur 6 von 20 Sternen mit genug gueltigen Punkten.
- **Ergebnis:** Keiner dieser 6 Sterne zeigt signifikante Variabilitaet
  (`excess_sigma` 0.11-0.98, Schwelle 4.0). Ein kleiner (~3-5 %)
  Helligkeitsunterschied zwischen den zwei Visits betraf alle 6 Sterne
  gleichgerichtet -- ein Kalibrierungs-/Hintergrundeffekt, keine
  Sternvariabilitaet.

## 2. Abgleich mit bekannten veraenderlichen Sternen (Cross-Match)

- Alle 18 WFI-Detektoren des CAR-166-Mosaiks liegen in einem dicht mit
  bekannten LMC-Veraenderlichen besetzten Gebiet (3699 Katalogeintraege
  aus MACHO/EROS-2: 34-61 Variable, 49-199 periodische Variable, 2-13
  Bedeckungsveraenderliche, 6-15 RR-Lyrae pro Detektor).
- **Ein Treffer:** Der eigene Referenzstern `star_id=4` (WFI01) liegt
  2.6" von einem bekannten langperiodischen Veraenderlichen
  (EROS `lm0012m22954` / OGLE-LMC-LPV-47118, Semi-Regular-Variable,
  Periode 240.3 Tage) -- plausibel, aber nicht zweifelsfrei bewiesen.
  Passt konsistent dazu, dass dieser Stern in der eigenen 13-Tage-Messung
  *keine* Variabilitaet zeigt (240 Tage Periode >> 13 Tage Basislinie).

## 3. PSF-Photometrie (Experiment -- gescheitert)

- Versuch, die 79 % durch Saettigung verworfenen Messungen per
  PSF-Fitting statt Apertur-Photometrie zu retten.
- **Nicht erfolgreich:** Flussamplituden schwankten unphysikalisch
  (Faktoren -17 bis +50 zwischen Epochen nur 5h auseinander), auch bei
  unproblematischen, nicht gesaettigten Sternen. Vermutliche Ursache:
  zu grobes ePSF-Modell und/oder extreme Felddichte (~50.000 Quellen
  pro Detektor). Code bleibt dokumentiert im Repo, wird aber nicht
  produktiv genutzt -- Apertur-Photometrie bleibt die verlaesslichere
  Methode.

## 4. Lichtkurven ueber alle 18 Detektoren

- 15 von 18 Detektoren lieferten Daten (WFI16/17/18: 100 % 404-Fehler
  bei MAST, nicht mit der Pipeline zu beheben).
- 6000 Messungen, 87 % durch Saettigung als NaN markiert.
- **Ein Kandidat** (`wfi02_8`, `excess_sigma=8.75`) ueberschritt die
  Schwelle -- aber bei Pruefung: Fluss ist *innerhalb* jedes der zwei
  Visits stabil (2.5-4.0 % Streuung), springt nur *zwischen* den Visits
  um 37 %. Exakt das Kalibrierungsmuster aus Schritt 1, kein bekanntes
  Objekt in der Naehe (>150"). **Kein echter Fund.**

## 5. Dichtere Zeitabdeckung + Ensemble-Differenzphotometrie

- Versuch, die Visit-zu-Visit-Systematik direkt herauszurechnen statt
  nur zu dokumentieren: bis zu 75 Epochen pro Visit (statt 1-2),
  Ensemble-Detrending (jeder Stern normiert auf eigenen Median, Median
  ueber alle Sterne = Korrekturfaktor pro Epoche).
- **WFI02 lieferte dabei komplett keine Daten** (alle 150 Epochen
  404-Fehler) -- ein weiteres Beispiel fuer MAST-Datenluecken, die sich
  nicht vorhersagen lassen.
- WFI01 (76 von 150 Epochen): hoechster Wert `excess_sigma=2.51` (roh)
  bzw. `1.23` (nach Detrending), beide unter der Schwelle -- wieder
  `star_id=4`, der bekannte 240-Tage-Veraenderliche.
- **Die Methode funktioniert nachweislich:** Ensemble-Detrending
  reduzierte die Streuung von `star_id=4` von 3.64 % auf 1.81 %
  fractional RMS, ohne neue falsch-positive Kandidaten zu erzeugen.
  Trotzdem **kein neuer Fund** -- die 13-Tage-Basislinie bleibt zu kurz
  fuer die hier erwarteten Perioden (Monate bei LPVs).

## 6. Fotos vom Teleskop (`fotos_teleskop/`)

Nebenrecherche: Gibt es Aufnahmen, die Roman selbst mit seinen
Instrumenten gemacht hat? Nach mehreren Praezisierungsrunden (hardware-
Fotos vs. Instrumentendaten; Bordkamera vs. wissenschaftliche Aufnahmen)
zwei Antworten:

- **Keine Bordkamera:** Anders als beim James Webb Space Telescope gibt
  es laut oeffentlicher NASA-Recherche keine Kamera, die Roman selbst
  (z.B. beim Entfalten) im All zeigt -- alle gefundenen "Kamera"-Aufnahmen
  von Entfaltungstests waren Boden-/Clean-Room-Tests, echte
  Inflight-Entfaltungen wurden nur per Telemetrie bestaetigt.
- **Echte Instrumentenbilder gibt es, in zwei Unterordnern:**
  - `nasa_pressebilder/`: 50 offizielle NASA/STScI-Dateien aus den
    sieben "First Images"-Releases (Orionnebel, Abell 3128,
    galaktisches Zentrum, Carina-Nebel-Komplex, Grosse Magellansche
    Wolke, Fornax A/NGC 1317, Beta-Carinae-Koronagraf, Dezember 2026)
    plus ein Koronagraf-Bodentestbild und zwei Koronagraf-Grafiken zu
    11 Ursae Minoris (22. Dezember 2026), aus echten Instrumentendaten. Dateien sind fortlaufend nach
    Hinzufuegungsreihenfolge nummeriert (01-50, siehe `index.csv`).
  - `eigene_vorschaubilder/`: 21 selbst aus MAST-Rohdaten gerenderte
    Vorschaubilder (alle 18 CAR-166-Detektoren, 3 von 4 CAR-910-
    Detektoren). CAR-912 und CAR-167 waren fuer **jeden** getesteten
    Detektor und jede von bis zu 6 Kandidaten-Epochen komplett
    unzugaenglich (durchgaengig 404 bei MAST).

## 7. CAR-910 (Early GBTDS observations): Entdeckung -- es ist ein Raster-Scan, keine Stare-Sequenz

Im Rahmen der fortgesetzten Suche nach Auffaelligkeiten wurde das
bisher unerforschte Feld CAR-910 (galaktische Bulge, Pilotbeobachtungen
fuer den spaeteren Microlensing-Survey GBTDS) untersucht.

- **Erste Struktur-Erkenntnis:** Die 504 Epochen von WFI01 verteilen
  sich exakt auf 6 Filter (F062, F184, F213, F106, F129, F158) mit je
  84 Epochen -- aber **jeder Filter kommt nur einmal vor**, nicht
  wiederholt. Die 6 Blocks gruppieren sich zu zwei "Farb-Visits": F062/
  F184/F213 zu Beginn (Tag 0, ~7.3h), F106/F129/F158 am Ende (Tag ~4.5,
  ~7.3h). CAR-910 ist damit kein Monitoring-Programm wie CAR 166.
- **Versuch:** Da jeder Filterblock 84 Epochen auf nur ~2.4 Stunden
  enthaelt (~1.7 min Kadenz), wurde vermutet, dass sich darin zumindest
  eine *kurze* Lichtkurve bauen liesse (`scripts/08_car910_short_timescale.py`,
  Filter F158, Detektoren WFI01/WFI05/WFI10).
- **Tatsaechlicher Befund -- eine echte strukturelle Entdeckung:**
  Von 5020 Messungen waren **4971 (99 %) ungueltig** -- weit mehr als
  die 79-87 % Saettigungsausfall bei CAR 166. Der Grund ist nicht
  Saettigung: Fast jeder Referenzstern ist **nur in der allerersten
  Epoche messbar**, ab der zweiten bis dritten Epoche faellt seine
  Himmelsposition komplett ausserhalb des WCS-Gueltigkeitsbereichs der
  jeweiligen Aufnahme (`wcs.invert()` liefert NaN/NaN statt einer
  Pixelposition). Direkter Abgleich der Katalog-Koordinaten
  (`s_ra`/`s_dec`) besaetigt die Ursache: **Dieser Filterblock ist kein
  stehendes Feld, sondern ein Raster-/Mosaik-Scan.** Die Teleskop-
  Pointing-Position aendert sich bei fast jeder der 84 Aufnahmen
  (median ~237 Bogensekunden Schwenk alle ~100 Sekunden, insgesamt
  ueber ~3.84 Grad RA x 3.26 Grad Dec der Bulge verteilt, mit 24
  Richtungswechseln -- ein Zickzack-/Boustrophedon-Muster, typisch fuer
  eine Flaechen-Kartierung, nicht fuer eine Zeitserie).
- **Konsequenz:** CAR-910 (zumindest dieser F158-Block, vermutlich alle
  6 Filterblocks) ist eine fruehe **Flaechen-Kartierung/Pointing-
  Kalibrierung der GBTDS-Bulge-Region**, keine Zeitreihen-Beobachtung
  eines einzelnen Feldes. Eine Lichtkurve einzelner Sterne ist aus
  diesen Daten grundsaetzlich **nicht moeglich** -- nicht wegen
  Datenluecken bei MAST (wie bei CAR-912/CAR-167), sondern weil das
  Programm selbst methodisch anders angelegt ist als vermutet. Das ist
  die eigentliche "Auffaelligkeit" dieser Untersuchung: keine neue
  Sternvariabilitaet, aber eine bisher nicht dokumentierte strukturelle
  Eigenschaft des Programms. 0 Kandidaten gemeldet (`data/
  roman_variable_candidates_car910_f158_short.csv`) -- konsequent leer,
  weil praktisch keine Sterne genug gueltige Punkte fuer einen Test
  hatten, nicht weil echte Variabilitaet ausgeschlossen wurde.

## 8. Box-Least-Squares-Suche nach Bedeckungen/Transits (CAR 166)

Alle bisherigen Checks nutzten eine MAD-basierte Streuungsstatistik,
die eine kurze periodische Verdunkelung (Bedeckungsveraenderlicher,
Transit) leicht uebersehen kann. Mit Box-Least-Squares (der
Standardmethode aus der Kepler/TESS-Transitsuche) wurde das gezielt
auf den bereits vorhandenen, dichten CAR-166-Daten (WFI01, 76 Epochen,
Schritt 7) nachgeholt -- ohne neuen Download.

- **Kein Kandidat ueber der Signifikanzschwelle** (SNR >= 7): hoechster
  Wert 4.05 von 5 getesteten Sternen.
- **Methodisch interessant:** 4 der 5 Sterne konvergierten auf eine
  fast identische Periode (~1.44-1.48h) mit einer Transitdauer exakt am
  Rand des getesteten Dauer-Gitters -- ein Alias-Artefakt der
  Stichprobenkadenz (~5x die Median-Kadenz im zweiten Visit), kein
  echtes Signal. Die phasengefalteten Lichtkurven zeigen bei keinem
  Stern eine erkennbare kastenfoermige Verdunkelung.
- **Einschraenkung:** Mit nur zwei kurzen Visits sind nur Perioden
  <0.45 Tage ueberhaupt pruefbar -- fuer die in diesem Feld erwarteten
  laengeren Perioden (Bedeckungsveraenderliche: Stunden-Tage, LPVs:
  Monate) bleibt die Methode mit dieser Datenbasis blind.

**Fazit:** Auch mit einer dedizierten Transit-/Bedeckungsmethode kein
Hinweis auf periodische Helligkeitsaenderungen -- ein weiterer
konsistenter Nullbefund, plus eine methodische Lehre (Vorsicht bei
BLS-"Perioden" nahe kleinen Vielfachen der Abtastkadenz).

## 9. Suche nach bewegten Objekten (Asteroiden/TNOs) in CAR 166

Anlass: eine virale Social-Media-Behauptung, ein LLM habe automatisiert
128 bewegte Objekte (30 neue TNOs bis 68 AU) in Roman-Daten gefunden,
mit "0 Falsch-Treffern" in 44 Minuten. Seriös nachgestellt auf den
eigenen CAR-166-Daten (WFI01, 12 Epochen, 21.2h Basislinie): volle
Quellendetektion pro Epoche, Abgleich gegen ein "stehendes Feld" als
Referenz, Verkettung nicht gematchter Quellen zu Tracks, nur akzeptiert
bei >=4 Epochen und linearer Bewegung mit kleinem Residuum.

- **935 Roh-Tracks, 20 mit sauberer linearer Bewegung -- aber keiner
  ein glaubwuerdiger Fund.** Die implizierten heliozentrischen
  Entfernungen (ueber die Parallaxen-Geschwindigkeit) liegen bei
  **159 bis 1470 AU** -- weiter als der entfernteste bekannte TNO
  (Farfarout, ~132 AU). 20 gleichzeitige reale Objekte in diesem
  Bereich waeren mit der bekannten Population des aeusseren
  Sonnensystems unvereinbar.
- Alle 20 Tracks liegen im selben kleinen Himmelsausschnitt mit
  aehnlichen, sehr kleinen Geschwindigkeiten -- das Muster einer
  gemeinsamen Astrometrie-/WCS-Verschiebung zwischen Aufnahme-
  Untergruppen des Visits, nicht unabhaengiger Himmelskoerper.
- Das Feld ist extrem dicht (selbst bei sehr hoher Detektionsschwelle
  noch ~8000 Quellen pro Bild) -- zufaellige Verkettungen sind auch
  nach Filterung nicht ganz auszuschliessen.

**Fazit: Keine Bestaetigung bewegter Solar-System-Objekte.** Die
virale Behauptung (128 Funde, 0 Falsch-Treffer) laesst sich mit dieser
ernsthaften Nachstellung nicht stuetzen -- sie uebersieht vermutlich
genau die hier sichtbaren Fallstricke (Felddichte, Astrometrie-
Systematik, keine Entfernungs-Plausibilitaetspruefung, keine
Mehrfach-Nacht-/Ephemeriden-Bestaetigung).

## 10. Bewegte Objekte nahe der Ekliptik (Programm 1083, Detektor WFI01)

Feld bei RA 303,19 / Dec -19,97 (praktisch auf der Ekliptik), 98 Bilder
in F146, F106 und F158 ueber 12 Stunden (30. September bis 1. Oktober 2026
UTC).

**Kontrollen:** 100 von 100 kuenstlich eingesetzten Objekten wiedergefunden
(Test der Verknuepfung, nicht der Quellenerkennung); mit vertauschten
Aufnahmezeiten 0 Spuren; alle **6 bekannten Asteroiden**, die den Detektor
in dieser Zeit kreuzten, gefunden (bis V 23,5, Abweichung unter 0,6").

**Gefunden:** 23 Objekte, davon 6 bekannte: (125356) 2001 VW62,
(174510) 2003 BR68, 2022 UQ134, (796440) 2009 UT192, (832050) 2010 AG142,
(852216) 2008 SM62. Von den uebrigen (Nummern wie in
`data/roman_p1083_crossmatch_wfi01.csv`), ohne Treffer bei JPL SB-Ident:

| Einstufung | Nummern | Anzahl |
|---|---|---|
| in F106 und F158 nachgewiesen | 1, 3, 4, 5, 6, 10, 11 | 7 |
| fernes Objekt (siehe unten) | 13 | 1 |
| nur in einem Filter pruefbar (sonst ausserhalb des Detektors) | 12, 14, 16 (= 19), 22 | 4 |
| schwach oder durchgefallen | 8, 18, 20, 21 | 4 |

Geschwindigkeit und Richtung der schnelleren passen zu Hauptguertel-
Asteroiden.

**Nr. 13 (Nachpruefungen):** 0,78"/h westwaerts (RA 303,1329 / Dec -19,9574
bei MJD 61314,204).

- In **allen 98 Bildern** einzeln vermessen (Differenzbild, an Gaia DR3
  gebunden), Restfehler der Bahnanpassung 6 mas.
- **Entfernung aus der Bahnkruemmung: 42,6 AE** (formal 38-47, vorsichtiger
  35-54 AE aus dem Weglassen einzelner Zeitbloecke), also Kuiperguertel.
  Die Loesung bei 8 AE ist ausgeschlossen. Annahme: kleine radiale
  Geschwindigkeit (+-4 km/s aendert weniger als 1 AE).
- Gegenprobe: 257 unbewegte schwache Sterne zeigen keine Kruemmung
  (Ost 0,00 +- 0,15 mas/h^2), Objekt 13 zeigt 1,14 mas/h^2.
- Helligkeit (AB): F146 24,7 / F106 24,7 / F158 24,9, also etwa die Farbe
  von reflektiertem Sonnenlicht. Grob 50-100 km Durchmesser, je nach
  unbekanntem Rueckstrahlvermoegen.
- Kein Treffer bei JPL SB-Ident und keine passende Meldung in der Datei der
  nicht zugeordneten Beobachtungen des Minor Planet Center (ITF, +-90 Tage).

**Grenze der Entfernungsmethode:** An 6 bekannten, schnellen Asteroiden
(Strichabbildungen) stimmt sie nur bei 3 innerhalb von 2 Sigma, im
schlechtesten Fall um den Faktor 2,5 daneben. An einem bekannten fernen
Objekt konnte sie nicht geprueft werden.

**Was das noch nicht ist:** keine anerkannte Entdeckung. Eine Nacht ergibt
keine Umlaufbahn; nichts wurde an das Minor Planet Center gemeldet.

**Korrektur zu Abschnitt 9:** CAR 166 liegt 87 Grad von der Ekliptik
entfernt, dort war ein Nullergebnis zu erwarten. Bewegte Objekte in
Programm-1083-Daten sind entgegen meiner damaligen Skepsis gut auffindbar;
die Groessenordnung der im Tweet genannten rund 30 neuen fernen Objekte ist
nach Abschnitt 11 plausibel.

## 11. Ferne Objekte jenseits von Neptun (alle 18 Detektoren)

**Suche insgesamt:** 334 bewegte Spuren; 52 von 60 bekannten Kleinkoerpern,
die ueber die Detektoren zogen, wiedergefunden; kuenstliche Testobjekte auf
jedem Detektor zu 100 % (Test der Verknuepfung); bei vertauschten Zeiten auf
17 Detektoren keine, auf einem eine Spur. 271 Spuren ohne Katalogtreffer
(103 in F106 und F158, 142 in einem Filter, 26 in keinem; die letzten sind
zweifelhaft).

**24 langsame Objekte** sind einzeln vermessen. Alle erscheinen im
mitbewegten Stapel als Punktquelle
(`data/roman_p1083_distant_objects.png`).

### 11 mit gut eingegrenzter Entfernung

| Det/Nr | RA / Dec (Grad) | MJD | "/h / Richtung | Bilder | AE | Bereich AE | AB (F158) |
|---|---|---|---|---|---|---|---|
| 08/0 | 303.4312 / -19.9938 | 61313.982 | 0.83 / 256 | 97 | 47 | 44-51 | 23.8 |
| 14/1 | 302.9298 / -19.8118 | 61314.002 | 0.81 / 256 | 94 | 42 | 37-47 | 24.0 |
| 07/0 | 303.4438 / -20.1566 | 61314.005 | 0.83 / 257 | 101 | 48 | 41-58 | 24.5 |
| 07/16 | 303.5043 / -20.1090 | 61314.219 | 0.81 / 255 | 82 | 42 | 40-43 | 24.5 |
| 01/13 | 303.1329 / -19.9574 | 61314.204 | 0.78 / 258 | 98 | 43 | 35-54 | 24.8 |
| 03/3 | 303.1794 / -19.6659 | 61314.181 | 0.82 / 255 | 98 | 44 | 33-64 | 25.0 |
| 09/1 | 303.4716 / -19.8175 | 61314.100 | 0.80 / 258 | 80 | 47 | 41-55 | 25.4 |
| 15/0 | 302.9477 / -19.6326 | 61313.995 | 0.83 / 253 | 99 | 38 | 29-54 | 25.6 |
| 14/0 | 302.9368 / -19.8327 | 61314.091 | 0.58 / 257 | 92 | 64 | 49-91 | 25.8 |
| 15/1 | 302.9612 / -19.6362 | 61313.961 | 0.80 / 256 | 69 | 61 | 46-88 | 26.3 |
| 03/1 | 303.2292 / -19.7408 | 61313.995 | 0.80 / 256 | 72 | 42 | 35-50 | 26.3 |

### 13 mit nur grob bestimmter Entfernung

| Det/Nr | RA / Dec (Grad) | MJD | "/h / Richtung | Bilder | AE | Bereich AE | AB (F158) |
|---|---|---|---|---|---|---|---|
| 17/0 | 302.7511 / -19.8297 | 61314.134 | 0.78 / 257 | 97 | 37 | 26-63 | 24.7 |
| 16/6 | 302.7638 / -19.9866 | 61313.910 | 0.78 / 260 | 92 | 40 | 29-68 | 25.5 |
| 05/0 | 303.3548 / -19.8949 | 61314.007 | 0.82 / 256 | 85 | 42 | 28-82 | 26.0 |
| 10/1 | 303.0746 / -19.9667 | 61313.928 | 0.83 / 256 | 91 | 39 | 22-217 | 26.1 |
| 18/6 | 302.8568 / -19.6837 | 61314.154 | 0.71 / 252 | 57 | 64 | 44-118 | 26.4 |
| 05/1 | 303.4075 / -19.9209 | 61313.970 | 0.97 / 250 | 60 | 42 | 30-69 | 26.4 |
| 12/19 | 303.0591 / -19.6365 | 61313.987 | 0.79 / 254 | 20 | 71 | ab 22 | 26.6 |
| 06/11 | 303.3496 / -19.7513 | 61313.941 | 0.94 / 266 | 25 | 52 | ab 23 | 26.7 |
| 02/20 | 303.1552 / -19.8284 | 61314.188 | 0.79 / 258 | 20 | 24 | ab 9 | 26.7 |
| 10/8 | 303.0676 / -19.9282 | 61314.188 | 0.81 / 256 | 55 | 33 | 19-116 | 26.7 |
| 03/18 | 303.2519 / -19.7147 | 61313.765 | 0.83 / 255 | 28 | 44 | 30-84 | 26.8 |
| 07/12 | 303.4728 / -20.1474 | 61313.948 | 0.82 / 247 | 28 | 43 | 24-198 | 26.8 |
| 03/10 | 303.2051 / -19.7371 | 61313.919 | 0.92 / 247 | 30 | 62 | 38-179 | 27.0 |

### Pruefungen und Grenzen

- Entfernung aus der Bahnkruemmung; Bereich aus dem Weglassen einzelner
  Zeitbloecke (2 Sigma). Annahme: kleine radiale Geschwindigkeit.
- Die Methode ist an keinem bekannten fernen Objekt geprueft; bei schnellen
  Asteroiden lag sie bei der Haelfte ausserhalb ihrer Fehlergrenzen.
- Gegenprobe (`data/roman_p1083_curvature_test.csv`): unbewegte Sterne
  zeigen keine Kruemmung, die Objekte fast alle rund 1 mas/h^2 in
  Ost-Richtung. Je Objekt sind das 2 bis 9 Sigma.
- Minor Planet Center, nicht zugeordnete Meldungen
  (`data/roman_p1083_itf_check.csv`): innerhalb +-10 Tagen nichts in der Naehe;
  ueber +-90 Tage nur so viele lose Treffer (10'), wie zufaellig zu erwarten.
- Kein Treffer bei JPL SB-Ident. Objekte mit sehr unsicherer alter Bahn
  (z. B. 2020 KO54) kann dieser Abgleich nicht wiedererkennen.
- Grobe Groesse bei unbekanntem Rueckstrahlvermoegen: etwa 30 bis 200 km.
- **Es sind Kandidaten, keine anerkannten Entdeckungen.** Eine Nacht ergibt
  keine Umlaufbahn. Nichts wurde gemeldet.
- Nicht vermessen: 11/6 (nur F146/F106, keine messbare Position).
  Nicht untersucht: warum 8 bekannte Koerper fehlen.

**Meldedateien:** `data/mpc/` enthaelt ADES-Dateien fuer die 11 gut
eingegrenzten Objekte (lokal gegen `submit.xsd` geprueft, nichts verschickt)
und `ANLEITUNG.md`. Positionen an (125356) gegen JPL geprueft: 0,2" oder
besser.

## 12. CAR-912: Zeitreihen am Kugelsternhaufen M13 (alle 18 Detektoren)

**Daten:** Programm 1055, Filter F146, zwei Bloecke von je rund 17 h
(2. Oktober und 4./5. November 2026), 39 % der Flaeche in beiden Bloecken.
Gesucht wurde in jedem zweiten Bild (361 bzw. 366 je Detektor, Abstand
2,9 Minuten). Skripte `25` bis `29`.

**Umfang:** 273.939 Lichtkurven, davon 244.859 ohne Pixelfehler und nicht
am Rand. Heller, gesaettigter Sterne fehlen darin.

**Ergebnis:** 83 auffaellige Quellen, alle von Hand angesehen
(`data/roman_car912_candidates.csv`, Spalte `klasse`):

| Einordnung | Anzahl |
|---|---|
| Bedeckungsveraenderliche (2 davon bei Gaia bekannt) | 16 |
| pulsierend, laut VSX bekannt (SX Phe) | 5 |
| pulsierend, in keinem abgefragten Katalog | 2 |
| Helligkeitsausbruch (Flare) | 1 |
| einzelne flache Senke, Ursache offen | 1 |
| Senke stammt vom Nachbarstern | 2 |
| Echo eines hellen, bekannten Veraenderlichen | 21 |
| Messfehler (Beugungsstrahl, gesaettigter Nachbar, Pixel) | 8 |
| schwach oder unklar | 27 |

![Lichtkurven](data/roman_car912_lichtkurven.png)

**Beispiele** (Perioden aus der Lichtkurve, Koordinaten in Grad):

| RA | Dec | was |
|---|---|---|
| 250.3724 | +36.4680 | Doppelstern in Beruehrung, Periode 5,6 h, in beiden Bloecken |
| 250.4497 | +36.4364 | Bedeckungssystem, Minima rund 5 % und 3 %, Periode 9,54 h |
| 250.3280 | +36.5231 | Bedeckung alle 1,66 h, 30 % tief |
| 250.9333 | +36.8563 | pulsierend, 1,08 h, Schwankung rund +-5 % |
| 250.6286 | +36.3949 | pulsierend, 0,96 h, rund +-1 % |
| 250.2410 | +36.3860 | Flare, +36 %, klingt in rund 1,5 h ab |
| 250.4007 | +36.4366 | eine flache Senke, 3,4 %, rund 4 h |

"Neu" heisst hier nur: kein Eintrag innerhalb 1,5" in VSX, Gaia DR3
(Veraenderliche, Bedeckungssysteme), ZTF und ATLAS. SIMBAD war nicht
abrufbar. Nichts wurde irgendwo gemeldet.

**Gegenprobe mit allen Bildern** (auch der nicht durchsuchten Haelfte,
`scripts/28`): Bei 8 ausgewaehlten Quellen tritt die Aenderung in beiden
Haelften auf, ist bei drei Blendengroessen aehnlich und sitzt auf dem
Stern. Bei 2 weiteren kommt sie vom Nachbarn, darunter ein Stern mit
2-%-Senken, der sonst wie ein Planetenkandidat ausgesehen haette. Die
uebrigen 73 Quellen wurden so nicht geprueft.

**Kontrolle gegen Bekanntes:**

- Alle 5 vermessenen SX-Phe-Sterne aus VSX gefunden, Perioden stimmen auf
  wenige Prozent.
- Die hellen RR-Lyrae-Sterne von M13 sind gesaettigt. Ihre Schwankung
  taucht im Lichthof bei Nachbarn auf (z. B. V1555 Her: Katalog 7,50 h,
  gemessen 7,50 h). Das sind die "Echos".
- Von 103 Katalogeintraegen mit vermessenem Stern wurden nur 9 gefunden.
  Ein Teil ist erwartbar (AGN, lange Perioden). Mehrere Gaia-"RR Lyrae"
  (G 18 bis 19) sind aber auch in den unbearbeiteten Messwerten flach,
  obwohl sie stark schwanken muessten. Vermutlich Fehlklassifikationen im
  dichten Feld, nicht abschliessend geklaert.

**Planeten:** kein Kandidat, den die Daten als Planet ausweisen. Die eine
flache Senke (3,4 %) kann auch ein kleiner Stern oder Brauner Zwerg sein;
mit einem einzigen Ereignis ist das nicht zu trennen. Kuenstlich
eingesetzte Durchgaenge von 1,5 h wurden so wiedergefunden:

| Tiefe | Streuung <1,1 % | 1,1-1,6 % | 1,6-3 % | 3-5 % |
|---|---|---|---|---|
| 1 % | 17 % | 0 % | 0 % | 0 % |
| 2 % | 87 % | 4 % | 0 % | 0 % |
| 5 % | 100 % | 100 % | 68 % | 1 % |

Erdgrosse Planeten sind damit ausser Reichweite, und ein Nullergebnis sagt
nur etwas ueber grosse, kurzperiodische Begleiter an hellen Sternen.

Nachtrag: Inzwischen sind alle 18 katalogfremden Quellen mit allen Bildern
bestaetigt (nicht nur 8). Beschreibung in `entdeckungen.md`, Entwurf fuer die
VSX-Meldung in `data/vsx/ANTRAG.md`.

## 13. 48-Stunden-Zeitreihe in Carina (Programm 1098, alle 18 Detektoren)

**Daten:** 254 Aufnahmen derselben Stelle (RA 136,19, Dek -70,17; je 285 s,
F129), 18.-20.12.2026, als Parallelbeobachtung zum Koronagraphen. Median ein
Bild alle 5 Minuten, mit Pausen bis 8 Stunden; Daten decken rund 21 der 48
Stunden ab. Das Teleskop stand dabei fast still, deshalb ist die Messung
deutlich genauer als bei M13 (helle Sterne streuen um 0,3 %).

**Umfang:** 103.823 Lichtkurven, davon 99.027 ohne Randlage oder defekte
Pixel. 211 Quellen ueber den Schwellen, alle einzeln angesehen; 64 davon
mit allen Bildern neu vermessen (drei Blenden, Differenzbild).

**Ergebnis der Pruefung am Bild** (`data/roman_p1098_einordnung.csv`,
Bild `data/roman_p1098_lichtkurven.png`):

| Art | Anzahl |
|---|---|
| Bedeckungs- oder verformte Doppelsterne (periodisch) | 19 |
| einmalige Bedeckungen (Periode unbekannt) | 11 |
| Pulsations- bzw. andere periodische Sterne | 8 |
| Flares | 14 |
| Signal stammt vom Nachbarstern | 3 |
| Geraetefehler (einzelne Pixel) | 4 |
| unklar | 5 |

Dazu vier helle, uebersteuerte Sterne, deren Aenderung sich nur ueber ihre
Beugungsstrahlen zeigt (eine davon ist in Gaia als veraenderlich gefuehrt;
einer zeigt eine einzelne, etwa 10 Stunden lange Abschwaechung, einer
P = 3,48 h, einer P = 3,93 h). Der Stern mit Gaia-Eintrag hat P = 4,53 h
oder das Doppelte.

**Bemerkenswert:** Nr. 104 (23,4 mag, F129) hat eine Periode von 2,208 h mit
einer 40 % tiefen und etwa 16 Minuten kurzen Bedeckung, einer flachen zweiten
genau dazwischen und leichter Aufhellung zu dieser hin. Diese Form passt zu
einem sehr engen Paar mit heissem, kompaktem Partner (z. B. Typ HW Vir oder
Weisser Zwerg mit Begleiter). Ohne Farbe oder Spektrum ist das nicht
entscheidbar.

**Planeten:** Kein Kandidat, der als Planet gelten kann. Die flachsten
periodischen Einbrueche (Nr. 85: 4 %; Nr. 131: 3-5 %) sind V-foermig, was eher
fuer streifende Sternbedeckungen spricht; ausgeschlossen ist ein grosser
Begleiter damit nicht.

**Selbsttest** (kuenstliche 1,5-h-Einbrueche, Sterne mit Streuung unter
0,6 %): 5 % Tiefe in 60 % der Faelle gefunden, 2 % in 58 %, 1 % in 21 %. Ein
grosser Teil der Verluste liegt an den Pausen: Nur 64 % zufaellig gesetzter
Einbrueche fallen ueberhaupt in mindestens drei Bilder.

**Katalogabgleich** (`scripts/37_catalogs_p1098.py`): VSX (384 Eintraege im
Umkreis von 0,8 Grad) und die Veraenderlichen-Tabellen von Gaia DR3 (397).

- Von den 52 bestaetigten Quellen ist eine katalogisiert: Nr. 15
  (Bedeckungsstern, Katalogperiode 7,571 h, hier 7,575 h).
- Die uebrigen 51 stehen in keinem der beiden Kataloge. Ebenso die
  Nachbarsterne zu Nr. 55 und Nr. 63.
- Alle fuenf uebrigen hellen bzw. Nachbar-Quellen sind bekannt, die Perioden
  stimmen: Nachbar von Nr. 16 (5,914 h), heller Stern auf WFI18 (9,10 h), WFI01
  (7,86 h), WFI04 (VSX: EW, 7,01 h) und WFI02 (VSX: Rotationsveraenderlicher,
  2,86 Tage).
- Gegenrichtung: Von den katalogisierten Veraenderlichen mit vermessenem Stern
  haette nur Nr. 15 in 48 Stunden auffallen muessen; er wurde gefunden.

"Nicht im Katalog" heisst nicht sicher neu: SIMBAD (nicht erreichbar) und die
Fachliteratur sind nicht geprueft. Dass so schwache Sterne (bis 23 mag)
fehlen, ist zu erwarten.

**Weitere Einschraenkungen:** Perioden aus 48 Stunden mit Luecken sind bei
mehreren Quellen mehrdeutig (in der Tabelle vermerkt). Die Helligkeiten sind
grobe Werte (Blendenkorrektur von F146 uebernommen). Langsame Schwankungen um
1 % wurden nicht bewertet, weil sie vom Geraet stammen koennen.

## Gesamtfazit

Die Pipeline ist auf allen getesteten Feldern, Detektoren und
Zeitskalen **methodisch sauber, aber ohne neue Sternvariabilitaet**
geblieben. Das liegt plausibel an vier Faktoren, die sich durch alle
Schritte ziehen: (1) MAST stellt zum jetzigen fruehen Zeitpunkt nur
Commissioning-Daten bereit, keine echten GBTDS-Durchmusterungsdaten
(die erst ab 1. Januar 2027 beginnen); (2) die verfuegbaren Basislinien
(13 Tage, zwei Visits) sind fuer die in diesen Feldern erwarteten
Perioden (Monate bei LPVs) strukturell zu kurz; (3) wiederkehrende
MAST-404-Luecken (teils ganze Detektoren, teils einzelne Programme)
schraenken die effektive Stichprobe weiter ein; (4) CAR-910 ist, wie
in Punkt 7 gezeigt, gar kein Monitoring-Programm, sondern ein
Flaechen-Scan -- fuer Zeitreihen-Photometrie strukturell ungeeignet.
Jeder dieser Punkte ist dokumentiert, nicht verschleiert -- die
naechste sinnvolle Ausbaustufe waere eine laengere, echte
GBTDS-Basislinie ab 2027, sobald das eigentliche Monitoring-Programm
beginnt.

**Nachtrag (Abschnitte 10 und 11):** Die Aussagen oben betreffen die
Variabilitaets- und Transitsuche. Bei bewegten Objekten gibt es Funde:
bekannte Asteroiden und zahlreiche Kandidaten jenseits von Neptun.

**Nachtrag (Abschnitt 12):** Auch die Aussage "ohne neue
Sternvariabilitaet" ist ueberholt. CAR-912 liefert Bedeckungssysteme,
pulsierende Sterne und einen Flare, die in den abgefragten Katalogen
fehlen.

**Nachtrag (Abschnitt 13):** Die 48-h-Zeitreihe in Carina ist die bisher beste
Datenbasis: 52 auf dem Bild bestaetigte veraenderliche Quellen, keine davon ein
belegter Planet, 51 davon weder in VSX noch bei Gaia als veraenderlich
gefuehrt.
