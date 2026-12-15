"""Reuse the existing whole-plan supervisor/worker with a scoped final policy."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'whole-plan'))
import replay as driver
import backend as growth_module
from final_backend import diagnostic_final_backend


def main():
    """Fork this wrapper so both supervisor and worker use the same local policy."""
    original = growth_module.diagnostic_backend
    growth_module.diagnostic_backend = diagnostic_final_backend
    # The reused supervisor launches its __file__; redirect that process-local
    # reference to this wrapper. No existing source file or package is edited.
    driver.__file__ = str(Path(__file__).resolve())
    try:
        return driver.main()
    finally:
        growth_module.diagnostic_backend = original


if __name__ == '__main__':
    raise SystemExit(main())
