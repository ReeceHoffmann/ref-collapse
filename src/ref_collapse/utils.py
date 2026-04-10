"""Shared utilities for ref-collapse."""

import gzip
import json
from typing import Any


def load_file(path: str) -> Any:
    with gzip.open(path, "rb") as f:
        return json.load(f)


def print_progress(current: int, total: int, label: str) -> None:
    filled = int(20 * current / total) if total else 20
    bar = "#" * filled + "-" * (20 - filled)
    print(f"\r{label}: [{bar}] {current}/{total}", end="", flush=True)
