"""Physikalische und GPS-spezifische Konstanten (IS-GPS-200)."""

F_L1 = 1575.42e6            # Trägerfrequenz GPS L1 [Hz]
F_CHIP = 1.023e6            # C/A-Chiprate [Chips/s]
CODE_LEN = 1023             # Chips pro C/A-Codeperiode
CODE_PERIODE = 1e-3         # Dauer einer Codeperiode [s]
CODES_PRO_BIT = 20          # C/A-Perioden pro Navigationsbit (50 bit/s)
BITRATE = 50.0              # Navigationsdaten [bit/s]
C = 299_792_458.0           # Lichtgeschwindigkeit [m/s]

# Verhältnis Träger- zu Chipfrequenz: Code-Doppler = Träger-Doppler / 1540
TRAEGER_PRO_CHIP = F_L1 / F_CHIP   # = 1540

PRNS = tuple(range(1, 33))
