#!/usr/bin/env python3
"""False certificates must be rejected by check.py. usage: python3 certificates/check_rejected.py"""
import copy, json, os, random, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from check import diagram, matrix, cover, tower, hyperbolic

def accepted(c):
    """the part of check.py that decides on b = mr"""
    try:
        strand, ns, cr = diagram(c['pd'])
        if len(set(strand[s] for s in c['seeds'])) != c['bound']: return False
        {'matrix': matrix, 'cover': cover, 'tower': tower}[c['type']](c, strand, ns, cr); return True
    except ValueError: return False

random.seed(1); C = [json.loads(l) for l in open(os.path.join(here, 'certificates.jsonl'))]; tried = {}
def expect_rejected(kind, c):
    tried[kind] = tried.get(kind, 0) + 1
    if accepted(c): sys.exit('accepted a false certificate: %s, %s' % (kind, c['knot']))

for t in ('matrix', 'cover', 'tower'):
    S = [c for c in C if c['type'] == t]
    for c in random.sample(S, min(20, len(S))):
        assert accepted(c)
        d = copy.deepcopy(c); d['bound'] += 1; expect_rejected('a larger value of mr', d)                    # too few seeds
        d = copy.deepcopy(c); d['seeds'][0] = d['seeds'][1]; expect_rejected('two equal seeds', d)
        if t == 'matrix':
            d = copy.deepcopy(c); d['rows'][0] = [0]*4; expect_rejected('a trivial image', d)
            d = copy.deepcopy(c); d['rows'] = [[int(i == j) for j in range(4)] for i in range(4)]
            if d['q'] in (3, 4): d['rows'][0][1] = 1; expect_rejected('matrices that violate the relations', d)
        else:
            d = copy.deepcopy(c); d['images'] = [d['images'][0]]*len(d['images']); expect_rejected('a cyclic image', d)
        if t == 'cover':
            d = copy.deepcopy(c); d['h'] += 1; expect_rejected('a homology rank that is too large', d)
            if c['h']: d = copy.deepcopy(c); d['p'] = 4; expect_rejected('homology modulo a number that is not prime', d)
# after these changes a certificate can still be right by accident, so we count
n = m = 0
for c in C:
    if c['type'] == 'matrix': continue
    d = copy.deepcopy(c); p = d['images'][0]; r = list(range(len(p))); random.shuffle(r); q = p[:]
    for i in range(len(p)): q[r[i]] = r[p[i]]
    if p == q: continue
    d['images'][0] = q; m += 1; n += not accepted(d)
    if m == 200: break
if n < 0.8*m: sys.exit('conjugated images were noticed only in %d of %d cases' % (n, m))
tried['one image replaced by a random conjugate, of %d' % m] = n
# diagrams with one crossing changed belong to other knots
n = 0
for c in random.sample([c for c in C if c['type'] == 'matrix'], 40):
    d = copy.deepcopy(c); a, b, x, y = d['pd'][0]; m = 2*len(d['pd']); d['pd'][0] = [b, x, y, a] if b % m + 1 == y else [y, a, b, x]
    n += not accepted(d)
if n < 36: sys.exit('a changed crossing was noticed only in %d of 40 cases' % n)
tried['a changed crossing, of 40'] = n
# non-hyperbolic knots: the trefoil and a torus knot
for pd in ([[1, 5, 2, 4], [3, 1, 4, 6], [5, 3, 6, 2]], [[2, 8, 3, 7], [4, 10, 5, 9], [6, 2, 7, 1], [8, 4, 9, 3], [10, 6, 1, 5]]):
    if hyperbolic(pd) == 'yes': sys.exit('a torus knot was called hyperbolic')
for k, v in tried.items(): print('rejected: %s (%d)' % (k, v))
print('torus knots are not called hyperbolic')
