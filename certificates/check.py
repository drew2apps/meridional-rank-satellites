#!/usr/bin/env python3
"""Checks certificates.jsonl: for each knot, b = mr = "bound", hyperbolicity, and a lower bound for the genus.

usage: python3 check.py certificates.jsonl result.csv [part parts]
needs: python-flint (linear algebra mod p, ball arithmetic) and, only for hyperbolicity, snappy (triangulation of the
exterior and its gluing equations; the solution itself is certified here by an interval Newton step).

A line holds a PD code [a,b,c,d] (under-strand in, then counter-clockwise; labels 1..2n along the knot), "bound" many
seed strands named by an edge label, and their images. At a crossing with over-strand o the under-strands u, v satisfy
v = o^-1 u o if o runs b->d and v = o u o^-1 if o runs d->b. This is the Wirtinger presentation of the knot or of its mirror.
  matrix: seed i -> 1 + e_i * rows[i] in GL_4(F_q) (F_4 = {0,1,x,x+1} written 0,1,2,3). Lemma 8.1(1).
  cover : seeds -> permutations of N points with N-k cycles; H_1 of the branched cover X has rank >= h over F_p.
          k*mr >= N-1+h must give mr > bound-1. Lemma 8.1(2).
  tower : permutations of 6d points in 6 blocks of size d. On the blocks a meridian is a 3-cycle, its lifts to the points
          close up, and the stabiliser of a block acts on it by a non-abelian group. So pi_1(X) is not cyclic. Lemma 8.1(2).
"""
import sys, json, csv, itertools
from flint import nmod_mat, nmod_poly, acb, acb_mat, arb, fmpz_mat, ctx

def need(x, why):
    if not x: raise ValueError(why)

# ---------- diagram
def diagram(pd):
    n = 2*len(pd); need(sorted(x for c in pd for x in c) == sorted(2*list(range(1, n+1))), 'labels')
    nxt = lambda x: x % n + 1
    par = {i: i for i in range(1, n+1)}
    def find(x):
        while par[x] != x: x = par[x]
        return x
    for a, b, c, d in pd:
        need(nxt(a) == c and (nxt(b) == d or nxt(d) == b), 'orientation'); par[find(b)] = find(d)
    roots = sorted({find(i) for i in par}); idx = {r: i for i, r in enumerate(roots)}
    strand = {i: idx[find(i)] for i in par}
    return strand, len(roots), [(strand[b], strand[a], strand[c], nxt(b) == d) for a, b, c, d in pd]

def spread(nstr, cr, seeds, images, mul, inv):
    """colour all strands from the seeds, then test every crossing"""
    col = [None]*nstr
    for s, g in zip(seeds, images): need(col[s] is None or col[s] == g, 'seed clash'); col[s] = g
    todo = True
    while todo:
        todo = False
        for o, u, v, f in cr:
            if col[o] is None or (col[u] is None) == (col[v] is None): continue
            g, h = (col[o], inv(col[o])) if f else (inv(col[o]), col[o])
            if col[v] is None: col[v] = mul(h, mul(col[u], g))
            else: col[u] = mul(g, mul(col[v], h))
            todo = True
    need(None not in col, 'seeds do not colour the diagram')
    for o, u, v, f in cr: need(mul(col[o], col[v]) == mul(col[u], col[o]) if f else mul(col[v], col[o]) == mul(col[o], col[u]), 'relation')
    return col

# ---------- lower bounds
F4 = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
def field(q):
    if q == 4: return (lambda a, b: a ^ b), (lambda a, b: F4[a][b])
    need(q in (2, 3, 5), 'field'); return (lambda a, b: (a+b) % q), (lambda a, b: a*b % q)
def matrix(c, strand, ns, cr):
    add, mult = field(c['q']); R = range(4)
    def mul(A, B):
        out = []
        for i in R:
            row = []
            for j in R:
                s = 0
                for k in R: s = add(s, mult(A[i][k], B[k][j]))
                row.append(s)
            out.append(tuple(row))
        return tuple(out)
    I = tuple(tuple(int(i == j) for j in R) for i in R)
    def inv(A):                                   # finite group: last power before 1
        P = A
        for _ in range(4000):
            Q = mul(P, A)
            if Q == I: return P
            if A == I: return I
            P = Q
        need(False, 'order')
    need(c['bound'] == 4 and len(c['rows']) == 4, 'size')
    im = []
    for i, r in enumerate(c['rows']):
        need(any(r) and all(0 <= x < c['q'] for x in r), 'row')
        im.append(tuple(tuple(add(I[a][b], r[b]) if a == i else I[a][b] for b in R) for a in R))
    spread(ns, cr, [strand[s] for s in c['seeds']], im, mul, inv)     # images of rho(m_i)-1 are the four axes: rank one, they span

pm = lambda a, b: tuple(a[x] for x in b)
def pi(a):
    r = [0]*len(a)
    for i, x in enumerate(a): r[x] = i
    return tuple(r)
def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen:
            z = []
            while i not in seen: seen.add(i); z.append(i); i = p[i]
            out.append(z)
    return out
def orbit(gens, i=0):
    s, q = {i}, [i]
    while q:
        x = q.pop()
        for g in gens:
            if g[x] not in s: s.add(g[x]); q.append(g[x])
    return s
def cover(c, strand, ns, cr):
    im = [tuple(p) for p in c['images']]; N = len(im[0]); need(all(sorted(p) == list(range(N)) for p in im), 'perm')
    col = spread(ns, cr, [strand[s] for s in c['seeds']], im, pm, pi); need(len(orbit(col)) == N, 'transitive')
    k = N - len(cycles(col[0])); need(all(len(cycles(p)) == N-k for p in col), 'class')
    h = 0
    if c['h']:
        p = c['p']; need(p > 1 and all(p % d for d in range(2, int(p**.5)+1)), 'p is not prime')
        # H^1(X; F_p): functions on the edges (s, i) of the covering graph, zero on 2-cells and on cycles of meridians, modulo vertices
        rows = []; e = lambda s, i: s*N + i
        def row(plus, minus):
            r = [0]*(ns*N)
            for x in plus: r[x] += 1
            for x in minus: r[x] -= 1
            rows.append(r)
        for s in range(ns):
            for z in cycles(col[s]): row([e(s, i) for i in z], [])
        for o, u, v, f in cr:                     # o v = u o  or  v o = o u  as maps, right factor first
            A, B, C, D = (o, v, u, o) if f else (v, o, o, u)
            for i in range(N): row([e(B, i), e(A, col[B][i])], [e(D, i), e(C, col[D][i])])
        h = ns*N - nmod_mat(len(rows), ns*N, [x for r in rows for x in r], p).rank() - (N-1)
        need(h >= c['h'], 'homology')
    need(N-1+c['h'] > k*(c['bound']-1), 'inequality')
def tower(c, strand, ns, cr):
    d = c['d']; im = [tuple(p) for p in c['images']]; N = len(im[0])//d
    need(N == 6 and all(sorted(p) == list(range(6*d)) for p in im), 'perm')
    col = spread(ns, cr, [strand[s] for s in c['seeds']], im, pm, pi)
    down = []
    for p in col:
        b = tuple(p[d*s]//d for s in range(N)); need(all(p[x]//d == b[x//d] for x in range(N*d)), 'blocks'); down.append(b)
        need(sorted(map(len, cycles(b))) == [1, 1, 1, 3] and len(cycles(p)) == 4*d, 'cycle type')
    need(len(orbit(down)) == N, 'transitive')
    t = {0: tuple(range(N*d))}; q = [0]                              # Schreier generators of the stabiliser of block 0
    while q:
        s = q.pop()
        for p, b in zip(col, down):
            if b[s] not in t: t[b[s]] = pm(p, t[s]); q.append(b[s])
    G = [pm(pi(t[b[s]]), pm(p, t[s]))[:d] for p, b in zip(col, down) for s in range(N)]
    need(any(pm(x, y) != pm(y, x) for x in G for y in G), 'abelian'); need(c['bound'] == 4, 'bound')      # 2 mr >= 5+2

# ---------- genus: breadth of the Alexander polynomial mod a prime
def genus_bound(ns, cr, p=1000003):
    vals = []; n = ns - 1
    for t in range(1, n+2):
        M = [[0]*ns for _ in cr]
        for r, (o, u, v, f) in zip(M, cr):         # Fox derivatives of o v = u o  (resp. v o = o u)
            if f: r[o] += 1 - t; r[v] += t; r[u] -= 1
            else: r[v] += 1; r[o] += t - 1; r[u] -= t
        vals.append(int(nmod_mat(n, n, [x % p for r in M[:n] for x in r[:n]], p).det()))
    # Newton interpolation at 1..n+1
    co = vals[:]
    for j in range(1, n+1):
        for i in range(n, j-1, -1): co[i] = (co[i]-co[i-1])*pow(j, -1, p) % p
    P = nmod_poly([0], p); X = nmod_poly([0, 1], p)
    for i in range(n, -1, -1): P = P*(X - nmod_poly([i+1], p)) + nmod_poly([co[i]], p)
    a = [int(x) for x in P.coeffs()]; nz = [i for i, x in enumerate(a) if x]; need(nz and vals[0] in (1, p-1), 'Alexander')
    return (nz[-1]-nz[0]+1)//2

# ---------- hyperbolicity
def hyperbolic(pd):
    import snappy
    M = snappy.Link([tuple(x-1 for x in c) for c in pd]).exterior()
    for attempt in range(60):
        if certify(M): return 'yes'
        M.randomize()
    return 'not shown'
def certify(M):
    n = M.num_tetrahedra()
    if M.solution_type() != 'all tetrahedra positively oriented' or M.num_cusps() != 1: return ''
    eq = [list(map(int, r)) for r in M.gluing_equations('log')]; need(len(eq) == n+2, 'equations')
    # the sum of the edge equations is an identity, so n-1 edges and the meridian = 0 imply all; choose n-1 independent edges
    tot = [sum(r[j] for r in eq[:n]) for j in range(3*n)]; need(tot == [2]*(3*n), 'edge sum')
    # log z + log 1/(1-z) + log (z-1)/z = pi i for Im z > 0
    red = lambda r: ([r[3*j]-r[3*j+2] for j in range(n)], [r[3*j+2]-r[3*j+1] for j in range(n)], sum(r[2::3]))
    E = eq[1:n] + [eq[n]]
    ctx.prec = 212; pii = acb(0, arb.pi())
    A = [red(r) for r in E]; rhs = [2]*(n-1) + [0]
    # E[0..n-2] drop one dependent equation. If the matrix is singular the Newton step fails and we retriangulate.
    z = [acb(complex(x)) for x in M.tetrahedra_shapes('rect')]
    def F(z):
        L = [w.log() for w in z]; K = [(1-w).log() for w in z]
        return acb_mat(n, 1, [sum((a*l for a, l in zip(r[0], L)), acb(0)) + sum((b*k for b, k in zip(r[1], K)), acb(0)) + (r[2]-t)*pii for r, t in zip(A, rhs)])
    J = lambda z: acb_mat(n, n, [a/w - b/(1-w) for r in A for a, b, w in zip(r[0], r[1], z)])
    mid = lambda w: acb(w.real.mid(), w.imag.mid())
    try:
        for _ in range(7): z = [mid(w-s) for w, s in zip(z, J(z).solve(F(z)).entries())]
        rad = arb(0, 1e-20); box = [w + acb(rad, rad) for w in z]
        s = J(box).solve(F(z)).entries(); new = [w-x for w, x in zip(z, s)]            # interval Newton operator
    except (ZeroDivisionError, ValueError): return ''
    return n if all(b.contains_interior(w) and w.imag > 0 for b, w in zip(box, new)) else ''

if __name__ == '__main__':
    part, parts = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1); bad = 0; names = set()
    with open(sys.argv[2], 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['knot', 'b=mr', 'certificate', 'genus at least', 'hyperbolic'])
        for i, line in enumerate(open(sys.argv[1])):
            if i % parts != part: continue
            c = json.loads(line)
            try:
                need(c['knot'] not in names, 'name occurs twice'); names.add(c['knot']); need(c['bound'] in (4, 5), 'bound')
                need(len(c['rows' if c['type'] == 'matrix' else 'images']) == c['bound'] == len(c['seeds']), 'number of images')
                strand, ns, cr = diagram(c['pd']); need(len(set(strand[s] for s in c['seeds'])) == c['bound'], 'number of seeds')
                {'matrix': matrix, 'cover': cover, 'tower': tower}[c['type']](c, strand, ns, cr)
                w.writerow([c['knot'], c['bound'], c['type'], genus_bound(ns, cr), hyperbolic(c['pd'])])
            except (ValueError, KeyError, IndexError, TypeError) as e: bad += 1; w.writerow([c.get('knot'), 'FAILED', c.get('type'), repr(e), ''])
            f.flush()
    print('part', part, 'of', parts, 'failures', bad); sys.exit(bad > 0)
