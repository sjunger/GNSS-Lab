"""GPS-Lab – a GPS L1 C/A software receiver, built up stage by stage.

Stages:
  1. Acquisition (satellite search)          -> gpslab.acquisition
  2. Tracking (DLL, FLL/PLL, bit sync)       -> gpslab.tracking
  3. Navigation message                      -> gpslab.navigation
  4. Position fix                            -> gpslab.position
  5. Live operation                          -> gpslab.live
  6A. Jamming and spoofing guard             -> gpslab.guard

Helper modules:
  gpslab.constants  – physical and GPS constants
  gpslab.cacode     – C/A code generator (PRN 1–32)
  gpslab.iq         – reading and writing IQ recordings (hackrf_transfer etc.)
  gpslab.signalgen  – synthetic GPS signal generator for tests
"""

__version__ = "0.1.0"
