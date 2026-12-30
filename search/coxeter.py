#!/usr/bin/env python3
"""For which knots of certificates.jsonl does the lower bound mr >= 4 also follow from a finite Coxeter quotient?

usage: python3 search/coxeter.py certificates/certificates.jsonl result.csv

This is the test of Blair, Kjuchukova and Morrison for the reflection groups A4, D4 and H4: send the four seed strands to
reflections with linearly independent roots and ask whether the colouring extends over the diagram. All choices are tried.
Roots are computed modulo a prime in which 5 is a square, so that the arithmetic is exact. (Roots that are independent
modulo the prime are independent.) Knots with b = mr = 5 are skipped.
"""
import csv, itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certificates'))
from check import diagram

P = 1000081                                       # prime, 5 is a square modulo P (both are asserted below)
S5 = next(x for x in range(P) if x*x % P == 5)
assert all(P % d for d in range(2, 1001))
PHI = (1 + S5)*pow(2, -1, P) % P; IPHI = (PHI - 1) % P

def even(p): return sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2 == 0
def roots(name):
    """one root of each reflection; the roots of a group all have the same square length"""
    out = []
    if name == 'A4': out = [[int(i == a)-int(i == b) for i in range(5)] for a in range(5) for b in range(a+1, 5)]
    if name == 'D4':
        for a in range(4):
            for b in range(a+1, 4):
                for s in (1, -1): v = [0]*4; v[a], v[b] = 1, s; out.append(v)
    if name == 'H4':                                                          # twice the unit icosians
        out = [[2*int(i == a) for i in range(4)] for a in range(4)] + [list(s) for s in itertools.product((1, -1), repeat=4)]
        for p in itertools.permutations(range(4)):
            if even(p):
                for s in itertools.product((1, -1), repeat=3):
                    v = [0]*4; v[p[0]], v[p[1]], v[p[2]] = s[0]*PHI, s[1], s[2]*IPHI; out.append(v)
    seen, res = set(), []
    for v in out:
        v = tuple(x % P for x in v); w = tuple(-x % P for x in v)
        if v not in seen: seen |= {v, w}; res.append(v)
    return res
def group(name):
    R = roots(name); n = len(R); assert n == {'A4': 10, 'D4': 12, 'H4': 60}[name]
    idx = {v: i for i, v in enumerate(R)}; idx.update({tuple(-x % P for x in v): i for i, v in enumerate(R)})
    dot = lambda u, v: sum(a*b for a, b in zip(u, v)) % P
    refl = np.array([[idx[tuple((a - 2*dot(u, v)*pow(dot(v, v), -1, P)*b) % P for a, b in zip(u, v))] for v in R] for u in R])
    # refl[i][j]: root of s_j s_i s_j. Quadruples (0, x, y, z) of independent roots; the group is transitive on reflections
    x, y, z = [a.ravel() for a in np.meshgrid(*[np.arange(n)]*3, indexing='ij')]; G = np.array([[dot(u, v) for v in R] for u in R], dtype=object)
    q = [np.zeros_like(x), x, y, z]; M = [[G[a, b] for b in q] for a in q]     # Gram matrices; det != 0 mod P
    det = 0
    for p in itertools.permutations(range(4)):
        t = 1 if even(p) else -1
        for i in range(4): t = t*M[i][p[i]] % P
        det = (det + t) % P
    ok = np.array(det != 0, dtype=bool)
    return refl, [a[ok] for a in q]

def test(c, refl, start):
    strand, ns, cr = diagram(c['pd']); col = [None]*ns
    for s, a in zip(c['seeds'], start): col[strand[s]] = a
    rest = list(cr)
    while rest:
        later = []
        for o, u, v, f in rest:                    # reflections are involutions, so the direction of the crossing does not matter
            if col[o] is None or (col[u] is None and col[v] is None): later.append((o, u, v, f)); continue
            if col[u] is None: u, v = v, u
            w = refl[col[u], col[o]]
            if col[v] is None: col[v] = w
            else:
                good = col[v] == w
                if not good.any(): return False
                if not good.all(): col = [x if x is None else x[good] for x in col]
        if len(later) == len(rest): raise ValueError('seeds do not colour the diagram')
        rest = later
    return True

if __name__ == '__main__':
    groups = {g: group(g) for g in ('A4', 'D4', 'H4')}; count = {}
    with open(sys.argv[2], 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['knot', 'Coxeter quotients'])
        for line in open(sys.argv[1]):
            c = json.loads(line)
            if c['bound'] != 4: continue
            g = [n for n, (r, s) in groups.items() if test(c, r, s)]; w.writerow([c['knot'], ' '.join(g)])
            k = c['knot'][:2]; a, b = count.get(k, (0, 0)); count[k] = (a+1, b+bool(g))
    for k in sorted(count): print(k, 'crossings:', count[k][0], 'knots,', count[k][1], 'with a Coxeter quotient')
