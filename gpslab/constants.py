"""Physical and GPS-specific constants (IS-GPS-200)."""

F_L1 = 1575.42e6            # GPS L1 carrier frequency [Hz]
F_CHIP = 1.023e6            # C/A chip rate [chips/s]
CODE_LEN = 1023             # chips per C/A code period
CODE_PERIOD = 1e-3          # duration of one code period [s]
CODES_PER_BIT = 20          # C/A periods per navigation bit (50 bit/s)
BITRATE = 50.0              # navigation data [bit/s]
C = 299_792_458.0           # speed of light [m/s]

# Ratio of carrier to chip frequency: code Doppler = carrier Doppler / 1540
CARRIER_PER_CHIP = F_L1 / F_CHIP   # = 1540

PRNS = tuple(range(1, 33))
