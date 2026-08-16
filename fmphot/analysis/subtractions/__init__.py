"""Per-frame model subtraction, residual insert, and drizzle stacks.

Modules
-------
setup : Build ``fmphot.yaml`` and merged stamps for the fit.
insert : Paste residuals back into full frames and remosaic.
stack : Drizzle per-epoch subtracted stamps.
redo : Reload a finished fit and rewrite models/residuals.
"""
from fmphot.analysis.subtractions import insert, setup, stack

__all__ = ['insert', 'setup', 'stack']
