#!/usr/bin/env python3
"""Raw simulation output -> scan file (one row per grid point, with a header that records the parameters).

    workflows/collect_scan.py --runs runs/Npop100_eta1_noncog8_alpha1_delta4 --table tables/smooth_l6.dat --delta 4 --out scans/smooth_l6.dat

Same as ``python -m creevo.organize`` (which needs the package installed); this script finds the package in the checkout. Options: see --help.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.organize import main  # noqa: E402

if __name__ == "__main__":
    main()
