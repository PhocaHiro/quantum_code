"""Shared paths, local dependency setup, and file hashing for ECC experiments."""
import hashlib
import os
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent.parent
os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/ecc-mpl")
sys.path.insert(0, str(HERE / ".deps"))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()
