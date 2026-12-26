# Meldung an das Minor Planet Center (MPC)

Stand: 26. Dezember 2026. Es wurde **nichts verschickt**.

## Dateien

| Datei | Inhalt |
|---|---|
| `roman_p1083_mpc_start3.psv` | die 3 sichersten Objekte (24 Messungen), **damit anfangen** |
| `roman_p1083_mpc_alle.psv` | alle 11 Objekte mit gut eingegrenzter Entfernung (85 Messungen) |

Die 3 aus der Startdatei sind auch in der grossen Datei enthalten. Nach einer
Meldung der Startdatei duerfen sie **nicht noch einmal** mitgeschickt werden.

Namen im Format (`trkSub`): `R08000` = Detektor 08, Objekt 0.

## Vorher zu erledigen

1. In der Startdatei ist der Name schon eingetragen. In der grossen Datei
   `X. NACHNAME` ersetzen (zweimal): Initialen wie
   im Ausweis, Leerzeichen, Nachname, z. B. `J. Muster`. Nur ASCII
   (ae statt ae-Umlaut). Keine E-Mail-Adresse in die Datei schreiben.
   Der Name wird mit den Daten oeffentlich.
2. Die Bilder selbst ansehen (`../roman_p1083_distant_objects.png`). Wer
   meldet, steht dafuer gerade, dass die Nachweise echt sind.

## Wohin

E-Mail geht **nicht**: ADES-Dateien nimmt das MPC nur ueber das Webformular
oder curl an.

1. **Testen:** <https://minorplanetcenter.net/submit_psv_test>
2. **Einreichen:** <https://minorplanetcenter.net/submit_psv>
   - Datei auswaehlen
   - eigene E-Mail-Adresse fuer die Bestaetigung
   - Bestaetigungstext, der `NEW TNO` enthaelt, z. B.
     `NEW TNO - Roman archival, 3 candidates`
   - "Unusual object?": `TNO`
   - die angezeigte **submission_id** aufschreiben
3. **Danach sofort ein Ticket im Helpdesk:**
   <https://mpc-service.atlassian.net/servicedesk/customer/portals>

Schritt 3 ist noetig: Seit dem 11. Dezember 2026 bearbeitet das MPC Daten aus
oeffentlichen Archiven nur noch von verifizierten Einsendern
(<https://docs.minorplanetcenter.net/mpc-ops-docs/archival-submissions/how-to-submit-archival-observations/>).

## Textvorschlag fuer das Ticket

> **Subject:** Submitter verification: Roman (289) archival astrometry of TNO
> candidates, submission_id [EINFUEGEN]
>
> Hello,
>
> I submitted ADES astrometry measured in public Nancy Grace Roman WFI images
> (program 1083, MAST), submission_id [EINFUEGEN]. I am not yet a verified
> submitter for archival data and would like to be verified.
>
> The submission contains 3 candidate trans-Neptunian objects near the
> ecliptic (AB about 23.8 to 24.5), each with 8 single-frame positions over
> one night. Rates are about 0.8 arcsec/h. A fit to the curvature of the
> apparent path suggests distances of roughly 42 to 48 au (uncertainty about
> 37 to 58 au; this method has not been tested on a known distant object).
> None matched a
> known object in JPL SB-Ident, and I found no matching tracklet in the ITF.
>
> The analysis software was written and run with AI assistance. Checks:
> injected synthetic tracks were recovered (100/100 per detector); with
> shuffled frame times 17 of 18 detectors gave no track and one gave one;
> 52 of 60 known small bodies crossing the detectors were recovered;
> positions of (125356) agree with the JPL prediction to 0.2 arcsec or better.
>
> Questions: Is "IR" the right band code for the Roman F106 and F158 filters?
> Do I need a program code? Should anyone be listed as observers?
>
> I have 8 further candidates of the same kind and can send them if useful.

## Was danach zu erwarten ist

- Das MPC kann grosse Einsendungen nicht geprueft bekommen, bearbeitet nach
  eigener Angabe aber einzelne wissenschaftlich interessante Objekte. Anfragen
  koennen abgelehnt werden und monatelang warten.
- Messungen aus nur einer Nacht ergeben keine Umlaufbahn. Wahrscheinlich
  landen sie zuerst in der Datei der nicht zugeordneten Beobachtungen (ITF),
  ohne Bezeichnung.
- Andere koennen dieselben oeffentlichen Daten schon ausgewertet haben.

## Unsicherheiten in den Dateien

- **Filtercode `IR`:** Fuer die Roman-Filter gibt es keinen eigenen Code. Der
  echte Filter steht im Feld `remarks`.
- Die Helligkeiten in F106 und F158 sind AB-Werte aus der Kalibration der
  Bilder, nicht auf das V-Band umgerechnet.
- Die Datei besteht die lokale Pruefung gegen das Schema `submit.xsd` (Paket
  `iau-ades`). Das MPC prueft darueber hinaus weitere Dinge.
- Je Objekt wurden die Bilder mit dem besten Signal gewaehlt. Schwache Objekte
  (`R03001`, `R15001`: Signal/Rauschen um 6) sind grenzwertig.
