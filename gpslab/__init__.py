"""GPS-Lab – ein schrittweise aufgebauter GPS-L1-C/A-Empfänger in Software.

Stufen:
  1. Acquisition (Satellitensuche)          -> gpslab.acquisition
  2. Tracking                               -> (folgt)
  3. Navigationsnachricht                   -> (folgt)
  4. Positionsbestimmung                    -> (folgt)

Hilfsmodule:
  gpslab.konstanten  – physikalische und GPS-Konstanten
  gpslab.cacode      – C/A-Code-Generator (PRN 1–32)
  gpslab.iq          – Einlesen von IQ-Aufnahmen (hackrf_transfer u. a.)
  gpslab.signalgen   – synthetischer GPS-Signalgenerator für Tests
"""

__version__ = "0.1.0"
