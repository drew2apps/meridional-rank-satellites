#!/usr/bin/env python3
"""How far are the knots of SnapPy's census from the length bounds of Section 8?   usage: python3 search/lengths.py

A longitude lambda^a mu^p that is captured by at most three meridians has l*L <= 4 (a = 1, p = 0, +-2) or l*L <= 9
(a = 2, p = +-1, +-3) for its length L and the length l of the meridian on the maximal cusp. For each knot we take the
smallest value of l*L divided by the bound. Double precision; a test and not a proof.
"""
import os, sys, warnings
warnings.filterwarnings('ignore')
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from products import Cusp
out = []
for X in snappy.CensusKnots:
    M = snappy.Manifold(X.name())
    for _ in range(50):
        try: C = Cusp(M); break
        except Exception: M.randomize()                       # SnapPy did not find the cusp area with enough precision
    out.append((min([C.L(1, p)*C.l/4 for p in (-2, 0, 2)] + [C.L(2, p)*C.l/9 for p in (-3, -1, 1, 3)]), M.name()))
out.sort(); small = [n for r, n in out if r <= 1 + 1e-6]
print(len(out), 'knots,', len(small), 'with a slope inside the bounds:', *sorted(small, key=lambda n: tuple(map(int, n[1:].split('_')))))
print('next: %s with ratio %.4f' % (out[len(small)][1], out[len(small)][0]))
