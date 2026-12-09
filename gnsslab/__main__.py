"""Allows running as `python -m gnsslab …`."""
import sys

from .cli import main

sys.exit(main())
