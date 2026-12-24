#!/usr/bin/env python3
"""Train the CGT launch GCN and write the checkpoint and metrics (#287).

Same as ``python -m bubbleblower.train_ml_launch``. With a source checkout,
``src`` is added to ``sys.path`` when ``bubbleblower`` is not installed.
"""

from __future__ import annotations

import sys
from pathlib import Path

try:
    import bubbleblower  # noqa: F401
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from bubbleblower.train_ml_launch import main

if __name__ == "__main__":
    sys.exit(main())
