"""creevo: build, launch and post-process the CRE-evolution simulations (the `simulator/` part of the repository).

params    parameter tables (one line = one simulation, the line number is the seed)
tables    label tables and the recipes that expand them into the big tables of the paper
runner    build the C program and run one line of a table
organize  raw simulation output -> processed scan table (`python -m creevo.organize`)
paths     where things live in the checkout
"""

__version__ = "0.2.0"
