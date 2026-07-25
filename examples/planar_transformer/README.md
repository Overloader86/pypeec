# Planare PCB-integrierte Transformatoren mit PyPEEC

Dieses Toolkit baut auf PyPEEC auf und erlaubt die **Auslegung und Optimierung
planarer, in die Leiterplatte integrierter Transformatoren** innerhalb eines
vorgegebenen **X/Y/Z-Bauraums**.

Es adressiert genau die vier Punkte, die bei solchen Designs den Ausschlag geben:

| Anforderung | Umsetzung im Toolkit |
|---|---|
| Optimales PCB-Design in gegebener X/Y/Z-Dimension | Der Bauraum wird explizit aufgeteilt: Grundfläche zwischen Kern und Terminierung, Bauhöhe zwischen PCB-Aufbau und Kernplatten (`ptx/layout.py`) |
| Trade-off mit den Kernverlusten (Kern braucht einen Teil der Fläche) | Mittelschenkelfläche, Kern-Footprint und Plattendicke sind Sweep-Variablen; Kern- und Kupferverluste werden gegeneinander aufgetragen (Pareto-Front) |
| Termination Losses (Routing Trafo → Schalter) | Escapes, Via-Stacks, Rails und Pads sind eigene Domains und werden getrennt bilanziert |
| Kondensatoren als Teil des Kommutierungskreises | Die Kondensatoren sind als konzentrierte Impedanzen (ESR/ESL/C) an den Pads im PEEC-Gleichungssystem enthalten; die Stromaufteilung zwischen parallelen Kondensatoren wird mitgelöst |

## Schnellstart

```bash
cd examples/planar_transformer

# einen einzelnen Designpunkt rechnen (Report + Plots in ./output)
python run_single.py

# den Designraum durchsuchen (Ranking, Pareto-Front, CSV in ./output)
python run_sweep.py
```

Beide Skripte akzeptieren `--design`, `--tolerance`, `--output` und `--no-plot`.
Der Sweep nimmt zusätzlich `--sweep`.

Voraussetzung ist ein installiertes PyPEEC (`pip install pypeec`). Aus einem
Git-Checkout heraus genügt `PYTHONPATH=<repo-root>`.

Größenordnung der Rechenzeit auf vier Kernen: rund eine Minute pro Harmonische
für das mitgelieferte Referenzdesign (ca. 32 000 Voxel), also etwa vier Minuten
pro Designpunkt mit drei Harmonischen. Nicht baubare Designpunkte werden
sofort verworfen und kosten nichts.

## Aufbau

```
config/design.yaml       Designspezifikation (Bauraum, Kern, Stackup, Wicklungen,
                         Terminierung, Kondensatoren, Schalter, Arbeitspunkt)
config/sweep.yaml        Definition des Designraums (Variablen und Wertebereiche)
config/tolerance.yaml    numerische Optionen des PyPEEC-Solvers
ptx/spec.py              Einlesen, Defaults, Quantisierung, Konsistenzprüfungen
ptx/layout.py            Ableitung des Layouts aus dem X/Y/Z-Budget
ptx/geometry.py          Erzeugung der PyPEEC-Voxelgeometrie (Shape-Mesher)
ptx/operating.py         Wandlermodell (Harmonische der Anregung)
ptx/problem.py           PyPEEC-Problem (Materialien, Quellen, Harmonischen-Sweeps)
ptx/loss.py              Verlustbilanz inkl. ortsaufgelöstem iGSE-Kernverlustmodell
ptx/solve.py             Auswertung eines Designpunkts
ptx/study.py             Durchsuchen des Designraums, Ranking, Pareto-Front
ptx/report.py            Textreport, Plots, CSV-Export
```

## Modellierung

### Bauraum-Budget

Der Kern ist ein planarer E+I-Kern mit rechteckigem Mittelschenkel:

* **Grundfläche**: Der Kern-Footprint (`core.lx_core`, `core.ly_core`) liegt am
  unteren Rand des Bauraums. Der verbleibende Streifen darüber ist der
  Terminierungsbereich für Rails, Schalter- und Kondensator-Pads. Ein größerer
  Kern lässt weniger Platz für die Terminierung und verlängert das Routing.
* **Wickelfenster**: Innerhalb des Kern-Footprints teilen sich Mittelschenkel,
  Außenschenkel und Wickelfenster die Fläche. Der radiale Aufbau ist
  `w_build = min(Fenster_x, Fenster_y) - Abstände`. Ein größerer Mittelschenkel
  senkt die Flussdichte, verkleinert aber das Fenster und damit die Leiterbreite.
* **Bauhöhe**: `lz` wird aufgeteilt in untere Kernplatte, Luftspalt zur Kupferlage,
  PCB-Aufbau (`n_cu` Kupferlagen und Dielektrika), Luftspalt und obere Kernplatte.
  **Die Plattendicke ist der Rest des Höhenbudgets** — jede zusätzliche Kupferlage
  macht die Kernplatten dünner und erhöht dort die Flussdichte.

Die Außenschenkelbreite wird per Default so gewählt, dass die Flussdichte
ausgeglichen ist (jeder Außenschenkel führt den halben Fluss).

### Wicklungen

Zwei Wicklungsstile werden unterstützt:

* `connection: "series"` → **Spirale**. `n_turn` Umläufe pro Lage, Radius wächst
  pro Umlauf um einen Pitch, Lagen über Vias in Serie verkettet. Eine gerade
  Lagenzahl stellt sicher, dass beide Anschlüsse außen liegen (die inneren Enden
  sind immer paarweise über Vias verbunden).
* `connection: "parallel"` → **Ring**. Einwindige, offene Ringe, die über Vias an
  beiden Enden parallel gestapelt werden (typische Sekundärseite).

Die beiden Wicklungen liegen auf getrennten Kupferlagen; die Lagenzuordnung
(`winding.*.layer`) bestimmt die Verschachtelung und damit die Proximity-Verluste.

### Terminierung

Von jeder Wicklung führen zwei Escape-Leiterbahnen aus dem Wickelfenster in den
Terminierungsstreifen, dort über Via-Stacks auf die oberste Kupferlage und
weiter über zwei Routing-Reihen:

* **Hot-Reihe**: Escape → Rail → Schalter-Pad (`termination.switch_dist`)
* **Return-Reihe**: Escape → Rail → Kondensator-Pads (`termination.cap_dist`, `cap_pitch`)

Escapes, Vias, Rails und Pads bilden eigene Domains (`*_term`, `*_switch`,
`*_cap_n`), sodass die **Termination Losses** getrennt ausgewiesen werden.

### Kommutierungskreis und Kondensatoren

PyPEEC kennt keine kapazitiven Effekte und keine dielektrischen Gebiete. Die
Kondensatoren werden deshalb als **konzentrierte Impedanzen** eingebaut:

* Ein Kondensator-Pad ist eine Spannungsquelle mit dem Wert null.
* Der Innenwiderstand dieser Quelle ist die Kondensatorimpedanz
  `Z = ESR + j·(ω·ESL − 1/(ω·C))`, pro Harmonischer neu ausgewertet.

Damit schließt sich der Kommutierungskreis über die Kondensatoren, und PyPEEC
löst die **Stromaufteilung zwischen parallelen Kondensatoren** anhand der
tatsächlichen Rail-Impedanzen mit. Die Kondensatorverluste folgen aus den
extrahierten Klemmenströmen und dem ESR.

Der Schalter liegt als Serienelement im selben Kreis. Auf der spannungsgetriebenen
Seite ist `r_on` der Innenwiderstand der Quelle; die Durchlassverluste werden in
beiden Fällen analytisch aus dem Klemmenstrom bestimmt (ein Serienwiderstand an
einer Stromquelle beeinflusst die Stromverteilung nicht).

Der DC-Rail-Abschnitt jenseits der Kondensatoren (Kondensator → Schalter) ist
**nicht** Teil des Modells; modelliert wird der Pfad Schalter-Pad → Trafo →
Kondensator-Pads.

### Anregung und Harmonische

Die getriebene Wicklung (`operating.drive`) wird **spannungsgeprägt** angeregt,
die Lastwicklung **stromgeprägt**:

* Die Spannung prägt die Volt-Sekunden und damit den Kernfluss. Der Magnetisierungs-
  strom ist ein *Ergebnis* der Feldsimulation und nicht das Ergebnis einer
  analytischen Induktivitätsabschätzung — das ist für die Kernverluste entscheidend.
* Die Laststromvorgabe erzeugt die gegenläufige Durchflutung und damit die
  realen Proximity-Verluste.

Angeregt wird mit einer dreistufigen Rechteckspannung (`duty` = Anteil der
Halbperiode mit anliegender Spannung, `duty = 1` ist eine reine Rechteckspannung).
Es werden nur ungerade Harmonische gerechnet (Halbwellensymmetrie); pro Harmonische
läuft ein PyPEEC-Sweep, die Verluste werden aufsummiert.

### Kernverluste

Zwei Modelle werden ausgewertet und beide berichtet:

* **Komplexe Permeabilität** (`core.tan_delta`): lineares Verlustmodell, das im
  PEEC-Gleichungssystem selbst steckt. Es beeinflusst die Feldlösung, ist aber
  für Ferrite unter Rechteckanregung quantitativ nicht belastbar.
* **iGSE** (`core.steinmetz`): Das improved Generalized Steinmetz Equation-Modell
  wird **ortsaufgelöst pro Voxel** ausgewertet:
  1. Rekonstruktion des Zeitverlaufs `B(t)` aus den Phasoren aller Harmonischen,
  2. Projektion auf die Hauptachse der Flusstrajektorie,
  3. Auswertung von `p = (1/T)∫ k_i·|dB/dt|^α·(ΔB)^(β−α) dt` je Voxel,
  4. Integration über Schenkel und Platten.

  Die lokale Auswertung ist bei planaren Kernen wichtig, weil die Flussdichte
  in Platten, Ecken und Schenkeln stark unterschiedlich ist — eine Rechnung mit
  einer mittleren Flussdichte unterschätzt die Verluste systematisch.

`p_core` in der Verlustbilanz ist der iGSE-Wert. Der Wert aus der komplexen
Permeabilität wird zum Vergleich mit ausgewiesen.

## Referenzdesign

Das mitgelieferte `config/design.yaml` beschreibt einen 500-kHz-Transformator
(36 V Rechteck, 15 A Last, ca. 125 W) in einem Bauraum von 26 × 21 × 2,6 mm:
4-lagige Leiterplatte, Primär 2 × 2 Windungen in Serie, Sekundär 2 parallele
Einzelwindungs-Ringe, E+I-Kern mit 6 × 6 mm Mittelschenkel.

Die Auswertung liefert (rund 4 Minuten für drei Harmonische, ca. 32 000 Voxel):

```
LOSS BUDGET
    winding              =    1.001 W (23.5 %)
    termination          =    0.798 W (18.8 %)
    core                 =    1.202 W (28.3 %)
    capacitor            =    0.362 W ( 8.5 %)
    switch               =    0.890 W (20.9 %)
    total                =    4.252 W
    efficiency           =    96.59 %
```

Zwei Punkte sind hier bemerkenswert und zeigen, warum sich der Aufwand lohnt:

* Die **Terminierung der Sekundärseite** (0,70 W) verursacht mehr Verluste als
  die Sekundärwicklung selbst (0,42 W) — das Routing zu den Schaltern ist bei
  hohen Strömen kein Nebenschauplatz.
* Die **Kernverluste sitzen fast vollständig in den Platten** (1,10 W von 1,20 W),
  nicht in den Schenkeln. Grund ist das Höhenbudget: 4 Kupferlagen lassen nur
  0,6 mm Plattendicke übrig, und die Platten sind damit der Engpass des
  Flusspfads. Die Sättigungsprüfung (`saturation check ≈ 1,0`) markiert genau
  diese Grenze — mit dünneren Platten (kleineres `lz` oder mehr Kupferlagen)
  läuft der Kern in die Sättigung.

## Beispiel-Sweep

`config/sweep.yaml` variiert den Mittelschenkel (quadratisch, 4 bis 8 mm) bei
sonst unverändertem Design. Ergebnis von `run_sweep.py` (Verluste in W):

```
core.a_c   core.b_c    winding   termin.      core      cap.    switch     TOTAL
0.006      0.006         1.001     0.798     1.202     0.362     0.890     4.252
0.007      0.007         1.222     0.785     1.023     0.360     0.889     4.279
0.005      0.005         0.877     0.816     1.384     0.363     0.890     4.330
0.004      0.004     infeasible: w_out wird vom Voxelgitter nicht aufgelöst
0.008      0.008     infeasible: Leiterbahnen werden vom Voxelgitter nicht aufgelöst
```

Der Trade-off ist damit quantifiziert: von 5 auf 7 mm Mittelschenkel fallen die
Kernverluste um 26 % (1,38 → 1,02 W), während die Wicklungsverluste um 39 %
steigen (0,88 → 1,22 W), weil das Wickelfenster schrumpft und die Leiterbahnen
schmaler werden. Das Optimum liegt bei 6 mm — und es ist **flach**: über den
gesamten baubaren Bereich schwanken die Gesamtverluste nur um 2 %. Praktisch
heißt das, dass man den Mittelschenkel nach anderen Kriterien wählen kann
(Sättigungsreserve, verfügbare Kerngröße) ohne Verlustnachteil.

Die Terminierungs-, Kondensator- und Schalterverluste sind über den Sweep nahezu
konstant — sie hängen am Routing und am Arbeitspunkt, nicht am Mittelschenkel.
Um sie zu optimieren, muss man `termination.*`, `capacitor.*` oder den
Kern-Footprint variieren.

**Wichtig zur Interpretation der Grenzen**: Die beiden verworfenen Designpunkte
scheitern hier am *Voxelgitter*, nicht an einer Fertigungsregel — bei 8 mm
Mittelschenkel wäre die 0,49-mm-Leiterbahn herstellbar, nur nicht auf einem
0,4-mm-Gitter darstellbar. Wer den Bereich erweitern will, muss `mesh.dx/dy`
verfeinern und die längere Rechenzeit in Kauf nehmen.

## Ergebnisse

`run_single.py` gibt eine vollständige Bilanz aus (Bauraum, Wicklungsdaten,
Arbeitspunkt, Fluss, Verlustaufteilung, Kondensator-Stromaufteilung, Numerik)
und zeichnet Layout und Verlustbudget.

`run_sweep.py` bewertet alle Designpunkte, verwirft nicht baubare Varianten mit
Begründung, sortiert nach Gesamtverlusten und bestimmt die **Pareto-Front im
Kern-/Kupferverlust-Diagramm**. Alles landet zusätzlich als CSV in `output/`.

### Plausibilitätsprüfungen im Report

* `flux consistency` = Verhältnis aus simuliertem Kernfluss und dem aus den
  Volt-Sekunden erwarteten Fluss. Werte weit weg von 1 deuten auf eine
  Kurzschlusswindung, einen ungewollten Streupfad oder ein zu grobes Netz hin.
* `saturation check` = lokale Flussdichte (99. Perzentil) bezogen auf `core.b_sat`.
  Das Perzentil statt des Maximums, weil die Feldüberhöhung an der Schenkel-/
  Plattenkante netzabhängig ist; der Maximalwert wird zusätzlich ausgewiesen.
* `residual MMF` = Restdurchflutung (Magnetisierungsanteil) gegenüber der
  treibenden Durchflutung. Ein Wert nahe der treibenden Durchflutung bedeutet,
  dass die Lastwicklung nicht gegenkoppelt (falsches Vorzeichen oder offene Last).
* `solver convergence` zeigt an, ob alle Harmonischen konvergiert sind.

## Numerische Fallstricke

PyPEEC diskretisiert mit einem **uniformen Voxelgitter**. Daraus folgen harte
Randbedingungen, die das Toolkit aktiv prüft (`SpecError` statt stiller Fehler):

* **Abstände müssen aufgelöst sein.** `pcb.gap_trace` und `core.gap_xy` müssen
  mindestens 1,5 Voxel breit sein. Ein nicht aufgelöster Abstand verschmilzt
  benachbarte Windungen zu einem breiten Leiter — die Wicklung ist dann
  kurzgeschlossen und das Ergebnis komplett falsch (ohne Fehlermeldung).
* **Leiterbahnen müssen aufgelöst sein.** Gleiche Regel für die Leiterbreite.
* **Ringkerbe.** Beim Ringstil werden die Leiterbahnenden mit runden Kappen
  gepuffert. Ohne Korrektur schließt sich der Ring zu einer Kurzschlusswindung,
  die den Fluss vollständig kompensiert. Das Toolkit kürzt die Polylinie um eine
  halbe Leiterbreite und prüft die verbleibende Kerbe.
* **Vias.** Ein einzelnes 0,5-mm-Via ist auf einem 0,4-mm-Gitter nicht darstellbar.
  Ein Via-Feld wird deshalb durch ein flächengleiches Ersatzvia ersetzt und bei
  Bedarf auf zwei Voxel aufgeweitet (der Via-Widerstand ist gegenüber den
  Leiterbahnen vernachlässigbar).
* **Verlustwinkel.** `core.tan_delta` muss größer null sein, sonst wird das
  Gleichungssystem des Vorkonditionierers singulär.
* **Konvergenz.** Kerne mit hoher Permeabilität brauchen viele Iterationen;
  `config/tolerance.yaml` setzt deshalb `n_outer` deutlich höher als der
  PyPEEC-Standard und schaltet die teure Konditionszahl-Prüfung ab.

Die Voxelgröße ist damit der zentrale Kompromiss zwischen Auflösung und
Rechenzeit. Für ein Ranking von Designvarianten genügt ein gröberes Netz; für
Absolutwerte sollte die Netzunabhängigkeit über `mesh.dx/dy/dz` geprüft werden.

## Grenzen

* Keine kapazitiven Effekte und keine dielektrischen Gebiete (PyPEEC-Limitierung).
  Wicklungskapazitäten und die daraus folgenden Gleichtaktströme sind nicht erfasst.
* Lineare Materialien: keine Sättigung, keine feldabhängige Permeabilität.
* Kernverluste über Steinmetz-Parameter — nur im Gültigkeitsbereich der Parameter
  belastbar, ohne Temperatur- und Vormagnetisierungsabhängigkeit.
* Keine Schaltverluste, keine thermische Kopplung, keine Isolationsbewertung.
* Der Kern ist ein rechteckiger E+I-Kern ohne Luftspalt und ohne Verrundungen.
