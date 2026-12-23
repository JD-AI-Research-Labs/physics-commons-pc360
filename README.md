# PC-360 · Optimale Zustandspräparation bei begrenzter Kopplung und Anstiegsrate

**Die beste Steuerung hängt vom Badspektrum ab, selbst wenn Temperatur und ungestörte Übergangsraten identisch sind.** Die Kopplung verschiebt während der Vorbereitung die Energieniveaus. Deshalb kann eine schnelle Rampe in einem Bad optimal sein, während in einem anderen Bad eine langsamere Zwischenstufe besser kühlt.

Für die beiden analytischen Bäder und das Bad mit zwei Resonanzen bleibt das reine Hilfsqubit während der gesamten Vorbereitung in seinem Anfangszustand. Das Zielqubit kühlt durch thermische Relaxation über die vorgegebene endliche Dauer. Die Steuerung verändert seine Energielücke und damit die thermischen Raten. Huang und Dong geben die skalare Gleichung und die punktweise Maximierung des Kühlstroms in ihren Gleichungen (1) bis (3) an. Hier müssen die Lücke an beiden Enden zum Ausgangswert zurückkehren und die momentane Steigung unter der Gerätegrenze bleiben. Das bestimmt die zulässigen Rampen sowie die Übergänge der numerischen Einschließung. [Huang und Dong](https://arxiv.org/html/2604.21230v1)

Das Beispiel für kohärente Präparation ist der resonante Austauschpuls. Er überträgt die anfängliche Anregung des Zielqubits auch bei ausgeschaltetem Bad auf das reine Hilfsqubit. Basilewitsch und Mitautoren zeigten bereits den zeitoptimalen resonanten Austausch der Reinheit. Unser Ergebnis für dieses Beispiel ist der führende Fehlerkoeffizient 0,114170563011 im schwach gestörten, instantanen nicht-säkularen Redfield-Modell. Er gilt bei festem Endzeitpunkt, vorgegebener Endkalibrierung, den angegebenen Operatornormschranken für Stärke und Steigung sowie dem spezifizierten gaußschen Bad. [Basilewitsch et al.](https://arxiv.org/abs/2001.09107) · [Kalibrierung und Herleitung](transfer.md)

Für vorgegebene Anfangspräparation, Bad, verfügbare Hamiltonoperatoren und Endzeit bestimmen wir das globale Minimum der angegebenen Redfield-Gleichung als Grenzwert mit berechenbarem Fehler. Zu jedem Genauigkeitsziel liefert die Konstruktion einen Puls, der sowohl die maximale Stärke als auch die maximale Anstiegsgeschwindigkeit einhält. Die schwache thermische Störung hat zusätzlich eine nachweisbare Entwicklung erster Ordnung. Für einen konkreten Zahlenwert muss man die Daten des Geräts und die verfügbare Zeit angeben. [Globaler Beweis und Protokollkonstruktion](control.md)

| Gerechneter Fall | Ergebnis |
|---|---|
| Zwei Bäder mit gleicher Temperatur, gleichem ungekoppeltem Gleichgewicht und gleicher ungekoppelter Relaxationsrate | Bei gleicher Anfangsanregung und Frist sind für das erste Bad 0,700789 % und für das zweite 0,792183 % Restanregung optimal. Die Protokolle sind analytisch bestimmt. Ein Wechsel der Protokolle verschlechtert beide Ergebnisse. [Exakte Steuerungen für die verschobene Energielücke](gap.md) |
| Bad mit zwei spektralen Maxima | Über alle zulässigen zeitabhängigen Pulse des angegebenen Modells liegt die optimale Restanregung im Intervall **0,66171 % bis 0,66799 %**. Der berechnete Puls kühlt zunächst an der einen Resonanz und wechselt dann zur anderen. Alle 2.593 Stützpunkte des Pulses lassen sich ausgeben. [Protokoll, Berechnung und Fehlerschranke](discrete.md) |
| Echter Anregungsaustausch mit einem reinen Hilfsqubit | Unter den kalibrierten Anfangs- und Endwerten ist der globale führende Fehlerkoeffizient ungefähr 0,11417. Setzt man die Übergangsfrequenzen fälschlich auf ihre ungestörten Werte fest, erhält man nur 0,04446. Für das Modell gibt es eine beidseitige Schranke bei endlicher Badstärke. Ein Beispiel mit zwei Qutrits und reinen Wechselwirkungen erreicht den führenden Koeffizienten 0,12487 unabhängig vom Energienullpunkt. [Austauschpuls, Geräteannahmen und Grenze](transfer.md) |

Die numerische Genauigkeit und die Genauigkeit des physikalischen Modells sind verschiedene Fragen. In einem expliziten Qubit-Beispiel unmittelbar nach dem Einschalten sagt die unveränderte Redfield-Gleichung eine Zielwahrscheinlichkeit über eins voraus. Die Rechnung mit dem zugrunde liegenden Bad bleibt physikalisch und liefert einen positiven Fehler. Für ein angegebenes gaußsches Wärmebad enthält die Herleitung eine separate Abschätzung des Modellfehlers. [Badmodell, Positivität und mikroskopische Fehlergrenze](generator.md)

## Reproduktion

Vom Projektordner aus laufen diese drei Rechnungen mit Python 3 ohne Zusatzpakete.

~~~sh
python3 -I verify_gap.py
python3 -I verify_discrete.py
python3 -I verify_generator.py
~~~

Die Simulation beider gekoppelter Qubits braucht NumPy und SciPy. Wenn beide Pakete bereits vorhanden sind, genügt dieser Aufruf.

~~~sh
python3 -I verify_transfer.py
~~~

Für eine eigene, vom übrigen Python getrennte Installation erstellt die erste Zeile eine lokale Umgebung, die zweite installiert die beiden Pakete darin. Die dritte führt die Rechnung aus.

~~~sh
python3 -m venv .venv-pc360
.venv-pc360/bin/python -m pip install numpy scipy
.venv-pc360/bin/python -I verify_transfer.py
~~~

[Optimale Lückensteuerung](gap_output.txt) · [Globales numerisches Intervall](discrete_output.txt) · [Austauschpuls](transfer_output.txt) · [Modellfehler](generator_output.txt) · [Arbeitsprotokoll](log.md)

Physics Commons führt [Beitrag #109](https://github.com/OpenRSI-Foundation/physics-commons/issues/109) am 23. Dezember 2026 mit dem Status **AI-checked**. Für einen abgegrenzten Teil der Aufgabe gibt es inzwischen ein Prüfprogramm. Der Status bezieht sich auf die eingereichte Fassung. Die ursprüngliche Frage steht bei Jacobs. Lloyd und Montangero untersuchen die Information und Bandbreite von Steuerverfahren. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-360) · [Jacobs, Problem 7](https://arxiv.org/abs/1304.0819) · [Lloyd und Montangero](https://arxiv.org/abs/1401.5047)
