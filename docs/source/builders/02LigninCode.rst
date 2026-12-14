:orphan:

Lignin-Builder: Codeübersicht
==================================

:doc:`English version <02LigninCodeEN>`

Der Code liegt unter ``polymer_analysis/src/MakroLyzer/builder_modules/``.
Ein **Strang** ist ein zusammenhängendes Ligninmolekül einschließlich seiner
Verzweigungen; ein **Ensemble** besteht aus mehreren Strängen.
Die Topologie beschreibt Atome, Bindungen und Bindungsordnungen.
3D-Koordinaten werden beim räumlichen Aufbau ergänzt.
Die Bedienung erklärt :doc:`01Lignin`.

Ordnerstruktur
-------------------

.. code-block:: text

   builder_modules/
   ├── BuilderBase.py, BuilderMain.py, builder_registry.py
   ├── globalHelpers.py, template_io.py
   └── lignin/
       ├── builder.py, input.py, output.py
       ├── growth.py, plan.py, monomers.py
       ├── statistics.py, targets.py, search.py, sampling.py
       ├── ensemble.py, geometry.py, helpers.py
       ├── connections/   # Bindungschemie und räumliche Platzierung
       ├── templates/     # H/G/S-Vorlagen mit Atommarkierungen und Bindungen
       └── examples/      # Kommentierte TOML-Eingabe

Ablauf
-----------

``input`` liest die Eingabe; ``builder.LigninBuilder`` steuert den Aufbau.
Bei automatischer Erzeugung sucht ``search`` mithilfe von ``growth`` zunächst
chemisch gültige Topologien. ``statistics`` und ``targets`` bewerten deren
Eigenschaften und Zielabweichungen. ``ensemble`` organisiert anschließend den
3D-Aufbau mit UFF-Optimierung und Geometrieprüfung; ``output`` schreibt die
Ergebnisse. Im Topologie-Modus entfällt der 3D-Aufbau.
Gespeicherte Baupläne lassen sich direkt räumlich aufbauen; ein Ensemble-Archiv
wird ohne erneute Suche wiedergegeben.

Wie ein Strang wächst
--------------------------

1. ``growth.LigninStrand`` beginnt mit einer H-, G- oder S-Einheit. Gespeichert
   werden Atom- und Einheitenkennungen, Haupt- und Verzweigungsköpfe sowie die
   Aufbauhistorie.
2. Eine Erweiterung legt Zieleinheit, gerichtete Verknüpfung und eingehende
   Monolignolart(en) fest. Beim Verlängern wandert der Kopf des jeweiligen
   Pfades weiter. Eine neue Verzweigung erhält einen eigenen Pfad; der Kopf des
   übergeordneten Pfades bleibt erhalten. Auch ältere Einheiten können deshalb
   als Ansatzpunkt einer Verzweigung dienen.
3. ``connections.apply_linkage(..., place=False)`` erprobt die vollständige
   chemische Operation auf Kopien: reaktive Stellen und Vorläufer werden geprüft,
   Atome und Bindungen geändert und das Produkt validiert. Zusammengesetzte
   Operationen können zwei Einheiten auf einmal hinzufügen; das verbleibende
   Einheitenbudget berücksichtigt dies.
4. Erst eine erfolgreiche Erweiterung ersetzt den Strangzustand. Pfade,
   Motivzählung und Historie werden gemeinsam aktualisiert; bei einer Ablehnung
   bleibt der ursprüngliche Strang unverändert. Die Historie dient später als
   Rezept für den 3D-Aufbau.

Beispiel: Eine Verzweigung an G2 in ``G1–G2–S3`` lässt S3 als Hauptkopf bestehen.
Die neu angehängte Einheit wird zum Verzweigungskopf. Weitere Schritte können
beide Pfade verlängern, soweit ihre Chemie dies erlaubt.

Wie ein Ensemble gefunden wird
-----------------------------------

1. ``targets`` prüft Gesamtzahl der Einheiten, Strangzahl, erlaubte Chemie und
   Eigenschaftsziele. Jeder frische Versuch startet mit einer Einheit pro Strang.
   Das Wachstum wird für das gesamte Ensemble koordiniert; die Stranglängen
   dürfen unterschiedlich sein.
2. ``sampling`` leitet bevorzugte ganzzahlige H/G/S- und Motivzahlen aus den
   Zielanteilen ab. Fehlende Anzahlen gewichten Vorschläge, ohne diese Präferenzen
   verbindlich zu machen. Ein Vorschlag wählt Strang, Ansatzstelle, Verknüpfung
   und eingehende Art(en); ``branch_depth_factor`` gewichtet neue Verzweigungen
   in tieferen Ebenen.
3. ``search`` erprobt kleine Gruppen von Erweiterungen über die echten
   Strangoperationen. Chemisch ungültige Versuche werden verworfen. Vorübergehende
   Vorläufermotive sind nur bei unterstützten Operationen und ausreichender
   Restzahl an Einheiten erlaubt; im fertigen Kandidaten dürfen keine verbotenen
   Motive verbleiben.
4. Eine Bewertung der Teilstruktur lenkt den nächsten Schritt. Mit der
   Wahrscheinlichkeit ``exploration`` wird eine zufällige gültige Alternative
   gewählt, sonst eine der besten erprobten Alternativen. Bei blockiertem Wachstum
   geht die Suche begrenzt zu früheren Zwischenständen zurück und startet bei
   Bedarf neu. Eine bereits gefundene vollständige gültige Alternative bleibt
   als Rückfalllösung erhalten.
5. Fertige Ensembles müssen die exakten Anzahlen und die erlaubte Chemie
   einhalten. ``statistics`` berechnet ihre tatsächlichen Eigenschaften.
   Kandidaten innerhalb aller Zieltoleranzen stehen zuerst; danach entscheidet
   die Summe ``Priorität × (Abweichung / Toleranzbreite)²``. Die Breite ist für
   Anteile absolut und für Mn/Mw relativ zum Zielwert. Exakte Vergleiche markierter
   Graphen entfernen Duplikate unabhängig von Kennungen, Aufbau- und Strangreihenfolge;
   ``keep`` begrenzt die gespeicherten Kandidaten.
6. Verfehlt das beste gespeicherte Ensemble Ziele, wechseln sich frische
   Wachstumsversuche und Verfeinerungen ab: Ein Strang behält einen zufällig
   gewählten Anfang seiner Historie und baut den Rest neu auf; die anderen Stränge
   bleiben unverändert. Die Suche endet am Kandidaten-, Vorschlags- oder
   Neustartlimit. Jeder Erweiterungsversuch beansprucht Vorschlagsbudget,
   einschließlich verworfener Versuche und nachgebauter Historienanfänge.

Die Suche verwendet einen Zufallsgenerator mit Startwert (Seed). Sie ist eine
begrenzte Heuristik, keine kinetische Simulation und keine Garantie für die
bestmögliche Zielerfüllung. Ein ausgeschöpftes Budget beweist keine chemische
Unmöglichkeit.

Von der Topologie zur 3D-Struktur
--------------------------------------

``ensemble`` erprobt gespeicherte Kandidaten in ihrer Rangfolge. ``builder``
spielt die Historie jedes Strangs mit Koordinaten nach: Konnektoren platzieren
neue Einheiten, anschließend optimiert UFF die Struktur nach jeder Erweiterung.
Bei engen β-O-4- und umgekehrten Diarylether-Platzierungen folgen auf die ersten
Drehungen begrenzte Neigungen am Ansatzpunkt. Fehlgeschlagene Strangaufbauten
können mit veränderten Torsionen und Optimierungsstartwerten wiederholt werden.
Vor der Annahme werden Chemie, Konvergenz, Bindungslängen und starke Atomkontakte
geprüft.

Ein Kandidat wird erst gewählt, wenn alle Stränge bestehen. Bei einem frischen
Lauf kann innerhalb des Geometriebudgets der nächste vollständige Kandidat folgen;
erfolgreiche Stränge verschiedener Kandidaten werden nicht zu einem neuen
Ensemble vermischt. Zielerfüllung und Geometrieerfolg werden getrennt berichtet.
Scheitern alle Versuche, bleiben theoretische Pläne und Diagnosen erhalten;
fehlgeschlagene XYZ-Strukturen werden nicht exportiert. Der Topologie-Modus
wählt den besten theoretischen Kandidaten ohne diesen Schritt. Die Wiedergabe
eines Archivs baut nur das berichtete Ensemble nach, ohne Suche oder Wechsel
zu einem anderen Kandidaten.

Laufzeit steuern
---------------------

Jeder Wachstumsschritt optimiert ein größeres Molekül. Ringbildende Konnektoren
optimieren zusätzlich mehrere Platzierungsvarianten; fehlgeschlagene Geometrien
können Wiederholungen auslösen. Mehr Einheiten können die Laufzeit deshalb stark
erhöhen. Im Profil dominiert die UFF-Minimierung gegenüber der Topologieverwaltung.

Für automatische Ensembles begrenzt ``intermediate_iterations = 500`` im Abschnitt
``[geometry]`` optional jede Zwischenminimierung bei Platzierung und Wachstum.
Der letzte Durchlauf behält das volle Budget aus ``--builder-max-iterations``;
die Annahmekriterien bleiben gleich. Ohne Angabe gilt weiterhin das ursprüngliche
Budget pro Schritt. Konformationen und Erfolg der Wiederholungen können sich
ändern; bei Bedarf den Zwischenwert erhöhen. Archive speichern diese Einstellung
und verwenden sie beim Nachbau erneut.

Module in ``lignin/``
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 25 75
   :class: wrap-table

   * - Modul
     - Aufgabe
   * - ``builder.py``
     - Zentraler Einstieg: validiert Rezepte, baut Stränge auf und spielt gespeicherte Baupläne nach.
   * - ``input.py``
     - Liest TOML/JSON und stellt die kommentierte Beispieleingabe bereit.
   * - ``output.py``
     - Erstellt Laufordner, Markdown-Berichte, SVG-Zeichnungen und Exporte der Baupläne und XYZ-Dateien.
   * - ``growth.py``
     - Verwaltet Stränge, reaktive Stellen, Verzweigungen und Aufbauhistorie ohne Koordinaten.
   * - ``plan.py``
     - Speichert und lädt native Strangpläne; prüft ihre Konsistenz und die nachgebaute Chemie.
   * - ``monomers.py``
     - Lädt frische H/G/S-Monolignolvorlagen mit oder ohne Koordinaten.
   * - ``statistics.py``
     - Berechnet Zusammensetzung, Motive, Verzweigung, Molmassen und Dispersität.
   * - ``targets.py``
     - Prüft Zielvorgaben und bewertet, wie gut Stränge oder Ensembles sie erfüllen.
   * - ``search.py``
     - Erzeugt, vergleicht und verbessert Ensembles innerhalb vorgegebener Suchbudgets; entfernt Duplikate.
   * - ``sampling.py``
     - Gewichtet Wachstumsvorschläge anhand noch fehlender Einheiten und Motive.
   * - ``ensemble.py``
     - Verknüpft Suche, begrenzte 3D-Wiederholungen, Kandidatenauswahl und Speicherung des Ensemble-Archivs.
   * - ``geometry.py``
     - Variiert Torsionen für Wiederholungsversuche; prüft Konvergenz, Bindungslängen und enge Atomkontakte.
   * - ``helpers.py``
     - Gemeinsame ligninspezifische Werkzeuge für Atomsuche, Ringgeometrie, Drehungen und Kontaktbewertung.
   * - ``__init__.py``
     - Kennzeichnet das Lignin-Paket und beschreibt seinen Zweck.

Bindungschemie in ``connections/``
---------------------------------------

``operations.py`` enthält den Katalog der gerichteten Verknüpfungen und deren
Voraussetzungen. ``apply_linkage()`` wählt die passende chemische Operation aus.
``__init__.py`` stellt diese Operationen und die einzelnen Konnektoren bereit.

.. list-table::
   :header-rows: 1
   :widths: 55 45
   :class: wrap-table

   * - Modul
     - Motiv / Verknüpfung
   * - ``beta_O_4.py``
     - β-O-4 und die umgekehrte Aufbaurichtung 4-O-β.
   * - ``phenylcoumaran_beta_5.py``
     - Phenylcoumaran (β-5) mit Ringschluss.
   * - ``resinol_beta_beta.py``
     - Resinol (β-β) mit beiden Ether-Ringschlüssen.
   * - ``biphenyl_ether_5_O_4.py``
     - Diarylether (5-O-4 / 4-O-5).
   * - ``spirodienone_beta_1.py``
     - Spirodienon (β-1) einschließlich Prüfung der benötigten Vorläuferstruktur.
   * - ``diarylpropane_diol_beta_1.py``
     - Acyclisches Diarylpropan-Diol (β-1) einschließlich Entfernung der abgehenden Seitenkette.
   * - ``dibenzodioxocin_5_5_4_O_beta.py``
     - Dibenzodioxocin mit C5–C5-Bindung und beiden Ether-Verknüpfungen.

Jedes Chemiemodul enthält ``connect_*`` zum Verknüpfen, ``edit_*_topology`` für
Atom- und Bindungsänderungen und ``place_*`` für die räumliche Platzierung.
``place=False`` verwendet dieselbe Chemie ohne Platzierung und Optimierung.

Gemeinsame Infrastruktur
-----------------------------

``BuilderBase.py`` definiert den gemeinsamen Ablauf und die XYZ-Ausgabe.
``BuilderMain.py`` startet die in ``builder_registry.py`` registrierten Builder.
``template_io.py`` liest markierte XYZ-Vorlagen und explizite Bindungstabellen;
``globalHelpers.py`` übernimmt unter anderem JSON-Prüfung, RDKit-Umwandlung und
UFF-Optimierung. Die Graphstruktur selbst stammt aus ``MakroLyzer/graphs.py``.

Weitere Builder erhalten ein eigenes Paket neben ``lignin/`` und eine Fabrik
in ``builder_registry.py``. Sie nutzen dieselbe Basisklasse; CLI-Argumente und
mitgelieferte Datendateien werden bei Bedarf ergänzt.

Lokale Zwischenoptimierung (experimentell)
---------------------------------------------

``lignin/relaxation.py`` wählt für jeden tatsächlichen Versuch die beweglichen
Atome aus: neue Einheiten, Anknüpfungsstelle, chemisch geänderte Teilnehmer,
eine Nachbarschale und räumliche Kontakte innerhalb von 6 Angstrom.
Vollständige Einheiten und betroffene Ringe bleiben zusammen. Der Builder gibt
explizite Teilnehmer-IDs vor; die höchste ID ist kein Ersatz dafür.
``globalHelpers.optimization_region()`` umfasst auch UFF-Aufrufe innerhalb der
Platzierung. Die übrigen Atome bleiben einschließlich Koordinatenrauschen und
Bindungsdehnungs-Wiederholung unverändert, behalten aber ihre Wechselwirkungen.

``geometry.relaxation="local"`` aktiviert diesen Modus für automatische Eingaben
und Ensemble-Archive. Ohne Angabe bleibt der globale Modus erhalten. Neue Archive
speichern Modus und Richtlinienversion 1. Explizite Pläne können in Python mit
``LigninBuilder(plan, relaxation="local").run()`` getestet werden.
Die finale Optimierung ist uneingeschränkt; lokale Konvergenz allein genügt
nicht für die abschließende Akzeptanz. Traces enthalten bewegliche/feste Atomzahlen;
optionales ``optimization_trace(timings=True)`` ergänzt Profilierungszeiten.
Lokale Wiederholungen einzelner Wachstumsschritte und Laufzeitgrenzen sind noch
nicht implementiert. Verbesserungen für große Moleküle sind noch nicht belegt.

Gestufte Platzierungsoptimierung
--------------------------------

``lignin/placement.py`` bewertet vollständige Versuchsprodukte von Resinol,
Spirodienon und Dibenzodioxocin in beiden Richtungen. Der Standard ``full``
behält Reihenfolge, Energieselektion und zwei Resinol-Durchläufe bei.
``geometry.placement="staged"`` (Version 1) prüft zunächst mit höchstens 100
Iterationen, verfeinert zwei Kandidaten anhand Bindungs-/Kontaktqualität und
Energie und erweitert die Auswahl bei Bedarf. Der zweite Resinol-Durchlauf ist
bedingt. Zwischen- und globale Iterationsgrenzen gelten weiterhin pro Minimierung.

Die Konnektoren liefern ihre ursprünglichen Platzierungskoordinaten zurück.
Erst nach der vollständigen Topologieänderung prüft ``use_relaxed_placement()``
die Atomzuordnung und übernimmt die passenden entspannten Koordinaten auf eine
Kopie. Traces markieren ``screen``, ``refine`` und ``retry``. Finale uneingeschränkte
UFF-Konvergenz und Akzeptanz bleiben erforderlich. Zwischenprüfungen mit
``require_final=False`` zertifizieren keine finale Geometrie. Alte Archive und
Eingaben behalten volle Auswertung; neue speichern Modus und Richtlinienversion.
