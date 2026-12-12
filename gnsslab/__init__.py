"""GNSS-Lab – a GNSS software receiver, built up stage by stage.

Signals: GPS L1 C/A, Galileo E1, BeiDou B1C and B1I, EGNOS (SBAS), GLONASS
L1OF and, in the L5 band, GPS L5, Galileo E5a and BeiDou B2a.

Stages:
  1. Acquisition (satellite search)          -> gnsslab.acquisition
  2. Tracking (DLL, FLL/PLL, bit sync)       -> gnsslab.tracking
  3. Navigation message                      -> gnsslab.navigation
  4. Position fix                            -> gnsslab.position
  5. Live operation                          -> gnsslab.live
  6A. Jamming and spoofing guard             -> gnsslab.guard
  6B. Galileo E1, OSNMA                      -> gnsslab.galileo, gnsslab.inav, gnsslab.osnma
  6D. EGNOS (SBAS)                           -> gnsslab.sbas
  7. BeiDou B1C and B1I                      -> gnsslab.beidou, gnsslab.bcnav1, gnsslab.b1i
  8. Space weather, own ionosphere data      -> gnsslab.spaceweather, gnsslab.ionomon
  9. GLONASS L1OF                            -> gnsslab.glonass, gnsslab.gnav
  10. L5 band: GPS L5, Galileo E5a, BeiDou B2a -> gnsslab.l5/cnav, e5a/fnav, b2a/bcnav2

Helper modules:
  gnsslab.constants  – physical and GPS constants
  gnsslab.cacode     – C/A code generator (PRN 1–32)
  gnsslab.iq         – reading and writing IQ recordings (hackrf_transfer etc.)
  gnsslab.signalgen  – synthetic GPS signal generator for tests
"""

__version__ = "0.1.0"
