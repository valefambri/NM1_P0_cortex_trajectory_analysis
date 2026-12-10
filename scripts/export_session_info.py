#!/usr/bin/env python3
"""Write package, platform, GPU and git metadata for the current environment."""

from __future__ import annotations

import argparse

from nm1_trajectory.reproducibility import write_session_info


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", default="session_info.json")
    args = parser.parse_args()
    write_session_info(args.output)
    print(args.output)


if __name__ == "__main__":
    main()

