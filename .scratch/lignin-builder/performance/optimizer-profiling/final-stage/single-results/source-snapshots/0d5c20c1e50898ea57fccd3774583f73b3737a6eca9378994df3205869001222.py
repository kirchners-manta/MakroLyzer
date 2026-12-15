"""Reuse whole-build analysis for uninterrupted final optimization."""

from pathlib import Path
import analyze_whole as analysis


if __name__ == '__main__':
    analysis.OUT = Path(__file__).resolve().parent / 'single-results'
    analysis.GUARDED_FINAL_LIMIT = 3000
    analysis.summary.ROOT = analysis.OUT
    analysis.main()
