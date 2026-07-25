"""
Design exploration toolkit for planar PCB-integrated transformers.

The toolkit is built on top of PyPEEC and covers the complete design loop:
    - "spec" - definition and validation of the design specification
    - "layout" - derivation of the layout from the X/Y/Z envelope budget
    - "geometry" - creation of the PyPEEC voxel geometry (shape mesher)
    - "operating" - converter model providing the harmonic excitations
    - "problem" - creation of the PyPEEC problem (materials, sources, sweeps)
    - "loss" - extraction of the complete loss budget from the solution
    - "solve" - evaluation of a single design point
    - "study" - exploration of the design space (trade-off and Pareto front)
    - "report" - text, CSV, and graphical reporting
"""

__license__ = "Mozilla Public License Version 2.0"
