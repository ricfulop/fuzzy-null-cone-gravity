"""Keep bare-module imports local to this track's pytest session."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
