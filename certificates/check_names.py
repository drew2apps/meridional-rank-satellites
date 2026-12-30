#!/usr/bin/env python3
"""Do the names in certificates.jsonl belong to the diagrams?  usage: python3 certificates/check_names.py

For each line SnapPy looks for a homeomorphism between the exterior of the diagram and the manifold that it stores under the
same name in its copy of the table of Hoste, Thistlethwaite and Weeks. A knot is determined by its exterior up to mirror image
(Gordon and Luecke). SnapPy returns a homeomorphism only if it has found a combinatorial isomorphism of triangulations.
"""
import json, os, sys, warnings
warnings.filterwarnings('ignore')
import snappy
bad = n = 0
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.jsonl')):
    c = json.loads(line); n += 1; ok = False
    if c['knot'] in ('13n_4587', '13n_4639'):       # not hyperbolic: no canonical triangulation to compare
        print(c['knot'], 'is not hyperbolic and is not compared'); continue
    M = snappy.Link([tuple(x-1 for x in t) for t in c['pd']]).exterior(); N = snappy.HTLinkExteriors['K' + c['knot'].replace('_', '')]
    for _ in range(100):
        try:
            ok = M.is_isometric_to(N); break
        except RuntimeError: M.randomize(); N.randomize()
    if not ok: bad += 1; print('no homeomorphism found:', c['knot'])
print(n, 'names,', bad, 'mismatches'); sys.exit(bad > 0)
