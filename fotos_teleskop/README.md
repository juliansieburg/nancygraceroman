# Aufnahmen des Nancy Grace Roman Space Telescope

Wichtig zur Einordnung: Alles in diesem Ordner sind Aufnahmen, die das
Teleskop **selbst** mit seinen eigenen Instrumenten gemacht hat --
keine Fotos, die das Teleskop (als Hardware) zeigen. (Eine Bordkamera,
die Roman selbst beim Entfalten im All fotografiert -- vergleichbar mit
der "Selfie"-Kamera des James Webb Space Telescope -- gibt es laut
oeffentlich verfuegbaren NASA-Quellen nicht; danach wurde ausfuehrlich
recherchiert, siehe Projektverlauf.)

## Zwei Unterordner, zwei Quellen

### `nasa_pressebilder/` -- offizielle NASA/STScI-Release-Bilder

50 offiziell von NASA veroeffentlichte Dateien: 46 Bilder aus den sieben
"First Images"-Releases vom Dezember 2026 (Orionnebel, Galaxienhaufen
Abell 3128, galaktisches Zentrum der Milchstrasse, Carina-Nebel-Komplex,
Grosse Magellansche Wolke/LMC-Balken, Galaxienpaar Fornax A/NGC 1317,
Beta-Carinae-Koronagraf) plus vier weitere zum Koronagrafen: ein Kamerabild
eines Bodentests (Nr. 26, "digging the dark hole", Laser-simulierter Stern),
das Flugdaten-Video zu Beta Carinae (Nr. 48) und zwei Grafiken aus dem
NASA-Blog vom 22. Dezember 2026 zum Stern 11 Ursae Minoris (Nr. 49 und 50).

Diese Bilder sind von NASA/STScI fuer die Oeffentlichkeit aufbereitet
(Farbkompositierung, Kontraststreckung etc.), zeigen aber echte
Instrumentendaten; viele sind in den Alt-Texten der NASA-Quellseiten
ausdruecklich als "A Roman Space Telescope image of ..." gekennzeichnet,
einige (etwa die Schaubilder Nr. 16 und 50) sind Erklaergrafiken aus
Instrumentendaten. Quelle: `science.nasa.gov` (Artikeltext, sieben Release-
Artikel) und `assets.science.nasa.gov` (Bilddateien), sowie
`images.nasa.gov` fuer das Koronagraf-Testbild und `www.nasa.gov` fuer
das Beta-Carinae-Flugvideo. Siehe `index.csv` fuer Dateiname, Kategorie,
Beschreibung und Quelllink pro Bild.

Hinweis zur Vollstaendigkeit: NASAs allgemeine Bild-Bibliothek
(`images.nasa.gov`) katalogisiert diese Release-Bilder NICHT einzeln --
dort fanden sich zur Suchanfrage "Nancy Grace Roman Space Telescope"
nur Hardware-/Presskonferenz-Fotos (siehe fruehere Version dieses
Ordners) und ein einziges echtes Kamerabild (PIA26279). Die eigentlichen
"First Images" mussten ueber die Artikelseiten auf `science.nasa.gov`
gefunden werden (verlinkt von der zentralen NASA-Pressemitteilung). Es
ist moeglich, dass NASA einzelne weitere Bilder noch nicht oder an
anderer Stelle veroeffentlicht hat.

### `eigene_vorschaubilder/` -- selbst gerenderte Rohdaten-Vorschauen

PNG-Vorschaubilder, die dieses Projekt selbst direkt aus den
wissenschaftlichen ASDF-Rohdaten im MAST-Archiv gerendert hat (Perzentil-
Stretch, Graustufen -- siehe `src/roman_mast/visualize.py:save_preview_png`,
Erzeugungsskript `scripts/07_render_own_previews.py`). Diese Bilder sind
unbearbeitete Rohdaten, keine NASA-Pressebilder -- im Gegensatz zu
`nasa_pressebilder/` ohne jede Farbkompositierung oder kuenstlerische
Aufbereitung, dafuer aber direkt nachvollziehbar aus denselben MAST-Daten,
mit denen auch der Rest dieses Repos arbeitet.

Abgedeckt sind alle vier oeffentlichen Roman-Programme aus
`data/roman_public_bulge_timedomain_observations.csv`:
- CAR 166 (Crowded Field Time Series, unser Hauptfeld): alle 18 Detektoren
- CAR-910 (Early GBTDS observations): 3 von 4 versuchten Detektoren
  (WFI04 scheiterte an mehreren Kandidaten-Epochen mit 404-Fehlern bei MAST)

**CAR-912 (zweites Crowded Field) und CAR-167 (Crowded Field Guiding)
fehlen komplett**: Fuer beide Programme lieferte MAST fuer *jeden*
getesteten Detektor und *jede* von bis zu 6 versuchten Kandidaten-Epochen
einen 404-Fehler beim Abruf der `_cal.asdf`-Datei -- die Rohdatenprodukte
scheinen fuer diese beiden Programme (zumindest fuer die fruehen Epochen)
oeffentlich nicht abrufbar zu sein, aehnlich den vereinzelten 404-Luecken,
die auch bei CAR 166 in Schritt 6 aufgefallen sind, nur hier durchgaengig.

Jeweils die erste erfolgreich abrufbare Epoche pro Detektor. `index.csv`
listet Dateiname, Programm, Detektor, Beobachtungs-ID, MJD und
Zielkoordinaten.
