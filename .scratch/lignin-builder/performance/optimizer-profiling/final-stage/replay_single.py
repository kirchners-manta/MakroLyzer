"""Reuse the existing whole-plan supervisor with an uninterrupted native final."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'whole-plan'))
import replay as driver
import backend as growth_module
from single_backend import diagnostic_single_backend


def main():
    """Keep every supervisor/worker setting except the declared final policy."""
    original_context = growth_module.diagnostic_backend
    original_file = driver.__file__
    growth_module.diagnostic_backend = diagnostic_single_backend
    driver.__file__ = str(Path(__file__).resolve())
    try:
        return driver.main()
    finally:
        growth_module.diagnostic_backend = original_context
        driver.__file__ = original_file


if __name__ == '__main__':
    raise SystemExit(main())
