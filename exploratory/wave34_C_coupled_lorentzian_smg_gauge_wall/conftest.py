"""Keep the track imports local for direct pytest invocations."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
