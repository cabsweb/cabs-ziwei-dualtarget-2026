"""Compatibility entry point for the input inventory."""

import json
import sys
from pathlib import Path

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tools.data_processors import inventory_inputs


if __name__ == "__main__":
    raw = Path(__file__).resolve().parents[1] / "data" / "raw"
    print(json.dumps(inventory_inputs(raw), indent=2, ensure_ascii=False))
