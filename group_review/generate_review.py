"""Build Group Review display indexes from the local Tau2EMatch sources.

Only generated display indexes are updated. Calculation sources, results and
personal review records are never changed, and no calculation is executed.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import build_groups

HERE = Path(__file__).resolve().parent


def generate(root=HERE):
    root = Path(root).resolve()
    for path in (root / "feynman-data.js", root / "data/diagrams.json",
                 root.parent / "script/reproduction.json", root.parent / "crosscheck/coverage.md"):
        if not path.is_file():
            raise ValueError(f"Missing review input: {path}")
    return build_groups.refresh(root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    try:
        generate()
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError) as exc:
        print(f"Review generation failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
