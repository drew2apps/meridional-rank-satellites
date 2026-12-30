#!/usr/bin/env python3
"""Counts of Table 2 of the paper from result.csv.  usage: python3 certificates/summary.py [result.csv]"""
import csv, os, sys
from collections import Counter
f = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'result.csv')
R = list(csv.DictReader(open(f))); H = [r for r in R if r['hyperbolic'] == 'yes']
print(len(R), 'certificates,', len(H), 'of hyperbolic knots; not shown to be hyperbolic:', *[r['knot'] for r in R if r not in H])
for (b, t, n), k in sorted(Counter((r['b=mr'], r['certificate'], r['knot'][:2]) for r in H).items()): print('b = mr = %s, %s crossings, %s: %d' % (b, n, t, k))
for b in '45': print('b = mr = %s, genus at least:' % b, dict(sorted(Counter(int(r['genus at least']) for r in H if r['b=mr'] == b).items())))
L = [r['knot'] for r in H if r['b=mr'] == '4' and int(r['genus at least']) < 2]
print(len(L), 'knots with b = mr = 4 for which Theorem C uses Theorem B:', *L)
