"""Where GNSS-Lab keeps its own files: ephemerides and almanacs, the stored
clock drift, OSNMA keys, satellite status and space weather.

Until December 2026 they were in the cache folder of the system. macOS may
empty ~/Library/Caches when the disk runs full, and did so on 18 December
2026 (disk 94 % full): almanacs, ephemerides and the OSNMA files were gone.
They now live where the system does not clear them:

* macOS:   ~/Library/Application Support/GNSS-Lab
* Linux:   $XDG_DATA_HOME/gnsslab (~/.local/share/gnsslab)
* Windows: %LOCALAPPDATA%\\GNSS-Lab (unchanged – Windows does not clear it)

What is still in the old cache folder is copied over once.
"""

from __future__ import annotations

import os
import shutil
import sys

NAME, LINUX_NAME = "GNSS-Lab", "gnsslab"


def old_cache_dir(name: str = NAME, linux_name: str = LINUX_NAME) -> str:
    """The former place (the system's cache folder)."""
    if sys.platform == "darwin":
        return os.path.expanduser(f"~/Library/Caches/{name}")
    if sys.platform.startswith("win"):
        return os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), name)
    return os.path.join(os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")),
                        linux_name)


def _new_dir() -> str:
    if sys.platform == "darwin":
        return os.path.expanduser(f"~/Library/Application Support/{NAME}")
    if sys.platform.startswith("win"):
        return os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), NAME)
    return os.path.join(os.environ.get("XDG_DATA_HOME", os.path.expanduser("~/.local/share")),
                        LINUX_NAME)


def data_dir() -> str:
    """Folder of GNSS-Lab's own files; takes over the old cache folder once."""
    new, old = _new_dir(), old_cache_dir()
    if new != old and not os.path.isdir(new) and os.path.isdir(old):
        try:
            shutil.copytree(old, new)
        except OSError:
            pass
    return new
