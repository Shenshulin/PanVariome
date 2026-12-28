"""Entry point for the Flet front-end (PanVariomeFlet)."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import flet as ft  # noqa: E402

from panvariome.flet_app.app import main  # noqa: E402

if __name__ == "__main__":
    ft.run(main)
