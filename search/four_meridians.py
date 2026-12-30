#!/usr/bin/env python3
"""Products of four meridians equal to lambda mu^p in the groups of the knots 8_20 and 9_42 (Section 8 of the paper).

usage: python3 search/four_meridians.py find  words.json      search (floating point); writes words and derivations
       python3 search/four_meridians.py check words.json      checks every derivation by free cancellation only

The group has two generators and one relator. A derivation is a list of cyclic words that starts with (product of the
meridians) (lambda^a mu^p)^-1 and ends with the empty word; each word comes from the one before by inserting a cyclic
permutation of the relator or its inverse and cancelling. So the check is exact. Capital letters are inverses.
"""
import heapq, itertools, json, math, os, sys, warnings
warnings.filterwarnings('ignore')
import numpy as np, snappy
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from products import Cusp, abelian, mat

KNOTS = {'8_20': 2, '9_42': 2}                    # name: genus
inverse = lambda w: w[::-1].swapcase()
def free(w):
    out = []
    for x in w:
        if out and out[-1] == x.swapcase(): out.pop()
        else: out.append(x)
    return ''.join(out)
power = lambda w, n: w*n if n >= 0 else inverse(w)*(-n)

def find(name, n=240, balls=150):
    M = snappy.Manifold(name); G = M.fundamental_group(); mu, la = G.peripheral_curves()[0]
    la = free(la + power(mu, -abelian(G, la)*abelian(G, mu))); assert abelian(G, la) == 0
    area = float(M.cusp_areas(policy='greedy')[0]); l = math.sqrt(area/abs(complex(M.cusp_info(0).shape).imag))
    m = mat(G.SL2C(mu)); c = m[1, 0]
    B = np.eye(2, dtype=complex) if abs(c) < 1e-9 else np.array([[(m[0, 0]-m[1, 1])/(2*c), -1], [1, 0]])
    k = np.linalg.inv(B) @ m @ B; s = np.sqrt(k[0, 1]/k[0, 0]/l); C = B @ np.diag([s, 1/s]); Ci = np.linalg.inv(C)
    conj = lambda w: Ci @ mat(G.SL2C(w)) @ C
    h = conj(la); lam = h[0, 1]/h[0, 0]; near = round(lam.real/l); nu = lam - near*l; nw = free(la + power(mu, -near))
    letters = [x for g in G.generators() for x in (g, g.upper())]; H = [(x, conj(x)) for x in letters]
    T = [(free(power(mu, a) + power(nw, b)), np.array([[1, a*l + b*nu], [0, 1]])) for a in range(-3, 4) for b in (-1, 0, 1)]
    seen, heap, tick = {}, [], itertools.count()
    def add(w, g):
        if abs(g[1, 0]) < 1e-5 or abs(g[1, 0]) > 5: return
        z = g[0, 0]/g[1, 0]; b = round(z.imag/nu.imag); a = round((z - b*nu).real/l); z -= a*l + b*nu
        key = (round(z.real*1e3), round(z.imag*1e3))
        if any((key[0]+i, key[1]+j) in seen for i in (-1, 0, 1) for j in (-1, 0, 1)): return
        g = np.array([[1, -a*l - b*nu], [0, 1]]) @ g; w = free(power(nw, -b) + power(mu, -a) + w)
        seen[key] = (w, g); heapq.heappush(heap, (abs(g[1, 0]), next(tick), w, g))
    for x, g in H: add(x, g)
    for _ in range(balls):
        if not heap: break
        _, _, w, g = heapq.heappop(heap)
        for tw, t in T:
            for x, h1 in H: add(free(w + tw + x), g @ t @ h1)
    # the n meridians with the nearest large horoballs, and mu itself
    X = [('', np.array([[1, l], [0, 1]], dtype=complex))]; L = []
    for w, g in seen.values():
        for tw, t in T:
            q = t @ g; z = q[0, 0]/q[1, 0]; L.append((abs(q[1, 0])**2 + 0.35*abs(z), free(tw + w), q))
    for _, w, q in sorted(L, key=lambda t: t[0])[:n]: X.append((w, q @ np.array([[1, l], [0, 1]]) @ np.linalg.inv(q)))
    X = [(w, 1, g) for w, g in X] + [(w, -1, np.linalg.inv(g)) for w, g in X]; A = np.array([g for _, _, g in X]); N = len(X)
    P = np.einsum('aij,bjk->abik', A, A).reshape(-1, 2, 2); Q = np.empty_like(P)                            # Q = P^-1
    Q[:, 0, 0], Q[:, 0, 1], Q[:, 1, 0], Q[:, 1, 1] = P[:, 1, 1], -P[:, 0, 1], -P[:, 1, 0], P[:, 0, 0]
    ok = np.abs(P[:, 1, 0]) > 1e-6; I = np.nonzero(ok)[0]; row = lambda R: np.c_[R[:, 1, 0].real, R[:, 1, 0].imag, R[:, 1, 1].real, R[:, 1, 1].imag]
    tree = cKDTree(row(Q[I])); best = {}
    for sign in (1, -1):                          # P_i P_j fixes infinity if and only if the lower rows of P_i and P_j^-1 agree up to sign
        for i, js in zip(I, tree.query_ball_point(sign*row(P[I]), 1e-6)):
            for j in js[:50]:
                j = I[j]; R = P[i] @ P[j]; t = R[0, 1]/R[0, 0]; a = round(t.imag/lam.imag); p = round((t - a*lam).real/l)
                if a < 1 or abs(t - a*lam - p*l) > 1e-3: continue
                f = [X[i//N], X[i % N], X[j//N], X[j % N]]; size = sum(len(x[0]) for x in f)
                if (a, p) not in best or size < best[a, p][0]: best[a, p] = (size, [[x[0], x[1]] for x in f])
    return [dict(knot=name, genus=KNOTS[name], mu=mu, **{'lambda': la}, a=a, p=p, factors=f) for (a, p), (_, f) in sorted(best.items())]

def cyclic(w):
    """cyclically reduced word, first in alphabetical order among its cyclic permutations"""
    w = free(w)
    while len(w) > 1 and w[0] == w[-1].swapcase(): w = w[1:-1]
    return min(w[i:]+w[:i] for i in range(len(w))) if w else ''
def moves(u, relator):
    R = {s[i:]+s[:i] for s in (relator, inverse(relator)) for i in range(len(s))}
    return {cyclic(u[:i] + r + u[i:]) for i in range(len(u)+1) for r in R}
def derive(w, relator, limit=20000):
    start = cyclic(w); before = {start: None}; heap = [(len(start), start)]
    for _ in range(limit):
        _, u = heapq.heappop(heap)
        if not u:
            path = []
            while u is not None: path.append(u); u = before[u]
            return path[::-1]
        for v in sorted(moves(u, relator)):
            if v not in before and len(v) <= len(start)+8: before[v] = u; heapq.heappush(heap, (len(v), v))
    raise ValueError('no derivation found')
def words(r):
    left = ''.join(w + power(r['mu'], e) + inverse(w) for w, e in r['factors'])
    return left + inverse(power(r['lambda'], r['a']) + power(r['mu'], r['p'])), r['mu'] + r['lambda'] + inverse(r['mu']) + inverse(r['lambda'])

def check(r):
    M = snappy.Manifold(r['knot']); G = M.fundamental_group()
    assert G.relators() == [r['relator']] and G.peripheral_curves()[0][0] == r['mu'], 'group'
    assert M.is_isometric_to(snappy.Link(r['knot']).exterior())
    N = M.copy(); N.dehn_fill((1, 0)); assert N.fundamental_group().num_generators() == 0                    # mu is a meridian
    assert abelian(G, r['lambda']) == 0 and all(e in (1, -1) for _, e in r['factors']) and len(r['factors']) == 4
    for w, path in zip(words(r), (r['identity'], r['commutator'])):
        assert path[0] == cyclic(w) and path[-1] == ''
        for u, v in zip(path, path[1:]): assert v in moves(u, r['relator']), 'step'

if __name__ == '__main__':
    if sys.argv[1] == 'find':
        out = [r for k in KNOTS for r in find(k)]
        for r in out:
            (r['relator'],) = snappy.Manifold(r['knot']).fundamental_group().relators()
            r['identity'], r['commutator'] = (derive(w, r['relator']) for w in words(r))
        with open(sys.argv[2], 'w') as f: json.dump(out, f, indent=1); f.write('\n')
    for r in json.load(open(sys.argv[2])):
        check(r); print('%s: lambda^%d mu^%d is a product of %d meridians' % (r['knot'], r['a'], r['p'], len(r['factors'])))
