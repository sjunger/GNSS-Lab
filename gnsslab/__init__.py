"""GNSS-Lab – a GNSS software receiver (GPS L1 C/A, Galileo E1), built up stage by stage.

Stages:
  1. Acquisition (satellite search)          -> gnsslab.acquisition
  2. Tracking (DLL, FLL/PLL, bit sync)       -> gnsslab.tracking
  3. Navigation message                      -> gnsslab.navigation
  4. Position fix                            -> gnsslab.position
  5. Live operation                          -> gnsslab.live
  6A. Jamming and spoofing guard             -> gnsslab.guard

Helper modules:
  gnsslab.constants  – physical and GPS constants
  gnsslab.cacode     – C/A code generator (PRN 1–32)
  gnsslab.iq         – reading and writing IQ recordings (hackrf_transfer etc.)
  gnsslab.signalgen  – synthetic GPS signal generator for tests
"""

__version__ = "0.1.0"
