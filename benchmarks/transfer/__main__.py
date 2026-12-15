"""Generate an immutable simulation with a separate scoring key."""

import argparse
from pathlib import Path

from .simulate import _simulate


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=348721)
    parser.add_argument("--repeats", type=int, default=12)
    args = parser.parse_args()
    _simulate(args.output, args.seed, args.repeats)


if __name__ == "__main__":
    _main()
