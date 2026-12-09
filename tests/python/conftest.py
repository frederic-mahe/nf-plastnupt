"""pytest configuration: put bin/ on sys.path so the helpers import."""

import sys
from pathlib import Path

BIN_DIR = Path(__file__).resolve().parents[2] / "bin"
sys.path.insert(0, str(BIN_DIR))
