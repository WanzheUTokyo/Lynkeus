"""Folders read and written by the downstream scripts, taken from the environment.

    LYNKEUS_SOURCE_DATA        source tables of the figures                               default  downstream/source_data
    LYNKEUS_FIGURES            panels and pages                                           default  downstream/figures
    LYNKEUS_DATA               the data release of the atlas: result tables of the analyses, display coordinates, corpus,
                               representations and the perturbation library               default  downstream/data
"""
from __future__ import annotations

import os
from pathlib import Path

DOWNSTREAM = Path(__file__).resolve().parent.parent


def _folder(variable: str, default: Path) -> Path:
    return Path(os.environ[variable]).expanduser() if os.environ.get(variable) else default


SOURCE_DATA = _folder("LYNKEUS_SOURCE_DATA", DOWNSTREAM / "source_data")
FIGURES = _folder("LYNKEUS_FIGURES", DOWNSTREAM / "figures")
DATA = _folder("LYNKEUS_DATA", DOWNSTREAM / "data")
