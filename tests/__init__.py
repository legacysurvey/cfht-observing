"""Tests for the CFHT observing tools."""

from pathlib import Path
import sys

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / folder) for folder in ('planning', 'tiles', 'kealahou')]
