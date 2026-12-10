"""creevo: build, launch and post-process the CRE-evolution simulations (the `simulator/` part of the repository).

params    parameter tables (one line = one simulation, the row number is the seed)
scans     scan files: processed results with a self-describing header; scan -> parameter table
runner    build the C program and run one row of a table
organize  raw simulation output -> scan file (`python -m creevo.organize`)
paths     where things live in the checkout
"""

__version__ = "0.3.0"
