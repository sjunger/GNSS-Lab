"""Ermöglicht den Aufruf als `python -m gpslab …`."""
import sys

from .cli import main

sys.exit(main())
