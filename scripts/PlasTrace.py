"""Run this release independent of the shell working directory."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PlasTrace.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
