#!/usr/bin/env python3
"""Peripheral products of two and three meridians in the knots of SnapPy's census (Section 8 of the paper).

usage: python3 search/products.py result.csv [part parts]          floating point; not a proof

The maximal cusp is lifted to the upper half-space such that the plane at height 1 bounds one of its horoballs. Let l be
the length of the meridian. For every other horoball, with centre x and diameter D, the group contains the meridian
      m_x = 1 + k [[x, -x^2], [1, -x]],   |k| = l/D,    and its inverse, with -k instead of k.
We look for products m_x m_y and m_x m_y m_z that fix infinity, that is, translations by a*lambda + p*mu.

  Two meridians.   m_x m_y is a translation of length L > 0 only if y - x = -2/k(x) and k(y) = k(x), and then D = l*L/4.
                   If a >= 1 then l*L >= cusp area >= 2 sqrt 3, so D > 0.86. The search uses all horoballs with
                   D >= DMIN, so up to rounding it finds every such product.
  Three meridians. The paper allows a >= 1 only for a = 2, p = +-1, +-3 and l*L <= 9 (Theorem A and Lemma 4.1). We also
                   look for a = 0, p = 3 (cubes of meridians). All triples with D >= DMIN and |x-y| <= the largest such L
                   are tried. Smaller horoballs are not, so this search is not exhaustive.
Triples in which two cyclically adjacent factors already have a peripheral product are left out.
The horoballs are found from the matrices of the group; their number must agree with SnapPy's own list.
"""
import csv, heapq, itertools, math, sys, warnings
warnings.filterwarnings('ignore')
import numpy as np, snappy
from scipy.spatial import cKDTree

DMIN = 0.10

def mat(m): return np.array([[complex(m[i, j]) for j in range(2)] for i in range(2)])

def abelian(G, word):
    """image of a word in H_1 = Z"""
    ex = lambda w: np.array([w.count(g) - w.count(g.upper()) for g in G.generators()])
    R = snappy.pari.matrix(len(G.relators()), G.num_generators(), [int(x) for r in G.relators() for x in ex(r)])
    v = [int(x) for x in R.matker()[0]]; return sum(a*int(b) for a, b in zip(v, ex(word)))

class Cusp:
    """upper half-space picture of the maximal cusp"""
    def __init__(self, M):
        self.M = M; G = M.high_precision().fundamental_group(False, False, False); mu, la = G.peripheral_curves()[0]
        self.area = float(M.cusp_areas(policy='greedy')[0]); shape = complex(M.cusp_info(0).shape)
        self.l = l = math.sqrt(self.area/abs(shape.imag))
        m = mat(G.SL2C(mu)); c = m[1, 0]                                         # the fixed point of mu goes to infinity
        B = np.eye(2, dtype=complex) if abs(c) < 1e-9 else np.array([[(m[0, 0]-m[1, 1])/(2*c), -1], [1, 0]])
        n = np.linalg.inv(B) @ m @ B; s = np.sqrt(n[0, 1]/n[0, 0]/l)
        C = B @ np.diag([s, 1/s]); Ci = np.linalg.inv(C); conj = lambda w: Ci @ mat(G.SL2C(w)) @ C
        h = conj(la); assert abs(h[0, 1]/h[0, 0] - l*shape.conjugate()) < 1e-2 and abs(abelian(G, mu)) == 1
        # now mu is z -> z + l. The census curve la is lambda + e*mu, and lambda is z -> z + lam
        self.lam = l*(shape.conjugate() - abelian(G, la)*abelian(G, mu))
        self.nu = self.lam - round(self.lam.real/l)*l                            # a shorter curve
        self.gens = [conj(g) for g in G.generators()]; self.gens += [np.linalg.inv(g) for g in self.gens]
    def reduce(self, z):
        """representative modulo the translations by l and lam"""
        b = np.floor(np.imag(z)/self.lam.imag + 1e-6); w = z - b*self.lam
        return w - np.floor(np.real(w)/self.l + 1e-6)*self.l
    def tree(self, pts):
        """search tree for reduced points, with their neighbours across the edges of the parallelogram"""
        P, I = [], []
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                q = pts + b*self.lam; q = q - np.floor(q.real/self.l + 1e-6)*self.l + a*self.l
                near = (q.imag/self.lam.imag > -0.01) & (q.imag/self.lam.imag < 1.01) & (q.real > -0.01) & (q.real < self.l+0.01)
                P.append(q[near]); I.append(np.nonzero(near)[0])
        P = np.concatenate(P); return cKDTree(np.c_[P.real, P.imag]), np.concatenate(I)
    def distinct(self, z):
        T, I = self.tree(z); keep = np.ones(len(z), bool); r = self.reduce(z)
        for i, near in enumerate(T.query_ball_point(np.c_[r.real, r.imag], 1e-4)):
            if keep[i]:
                for n in near:
                    if I[n] > i: keep[I[n]] = False
        return keep
    def from_group(self, dmin, slack):
        """centres modulo the peripheral group, and k. For g = [[a,b],[c,d]] the centre of g(infinity) is a/c, D = 1/|c|^2"""
        seen, heap, tick = {}, [], itertools.count(); cmax = 1/math.sqrt(dmin*slack)
        r = int(math.ceil(3/min(self.l, 3))) + 3; s = int(math.ceil(3/abs(self.lam.imag))) + 1
        T = np.array([[[1, a*self.l + b*self.nu], [0, 1]] for a in range(-r, r+1) for b in range(-s, s+1)])
        H = np.array(self.gens); TH = np.einsum('aij,bjk->abik', T, H).reshape(-1, 2, 2)
        def add(gs):
            c = gs[:, 1, 0]; gs = gs[(np.abs(c) < cmax) & (np.abs(c) > 1e-5)]
            if not len(gs): return
            z = gs[:, 0, 0]/gs[:, 1, 0]; w = self.reduce(z)
            for g, x, y in zip(gs, z, w):
                key = (round(y.real*1e3), round(y.imag*1e3))
                if any((key[0]+i, key[1]+j) in seen for i in (-1, 0, 1) for j in (-1, 0, 1)): continue
                g = np.array([[1, y-x], [0, 1]]) @ g; seen[key] = (y, g[1, 0]); heapq.heappush(heap, (abs(g[1, 0]), next(tick), g))
        add(H)
        while heap: add(heapq.heappop(heap)[2] @ TH)
        Z = np.array([v[0] for v in seen.values()]); c = np.array([v[1] for v in seen.values()])
        big = 1/np.abs(c)**2 >= dmin*(1-1e-7); Z, c = Z[big], c[big]; keep = self.distinct(Z)
        return Z[keep], -self.l*c[keep]**2
    def from_snappy(self, dmin):
        N = self.M.cusp_neighborhood(); N.set_displacement(N.stopping_displacement(0), 0)
        w = np.array([complex(h['center']) for h in N.horoballs(dmin/2*(1-1e-7), 0, full_list=True, high_precision=False)
                      if h['radius'] >= dmin/2*(1-1e-7)])
        tr = sorted((complex(t) for t in N.translations(0)), key=lambda t: abs(t.imag)); D = object.__new__(Cusp)
        D.l, D.lam = abs(tr[0].real), tr[1]                                      # one of SnapPy's two translations is real
        return int(D.distinct(D.reduce(w)).sum())
    def horoballs(self, dmin):
        for slack in (0.5, 0.2):
            z, k = self.from_group(dmin, slack)
            if len(z) == self.from_snappy(dmin): return z, k
    def slope(self, t):
        """(a, p) if the translation t is +-(a lambda + p mu)"""
        a = round(t.imag/self.lam.imag); p = round((t - a*self.lam).real/self.l)
        if abs(t - a*self.lam - p*self.l) > 1e-3: return None
        return (a, p) if (a, p) >= (0, 0) else (-a, -p)
    def L(self, a, p): return abs(a*self.lam + p*self.l)

def meridian(x, k): return np.array([[1+k*x, -k*x*x], [k, 1-k*x]])
def parabolic(g): t = g[0, 0]+g[1, 1]; return abs(abs(t.real)-2) + abs(t.imag) < 1e-6

def setup(M, dmin):
    """some triangulations have generators for which the list of horoballs has gaps; then we take another one"""
    for _ in range(200):
        if M.solution_type() == 'all tetrahedra positively oriented':
            C = Cusp(M); H = C.horoballs(dmin)
            if H: return (C,) + H
        M.randomize()
    raise ValueError('no complete list of horoballs')

def search(M, dmin=DMIN):
    C, z, k = setup(M, dmin); found = {}
    z2, k2 = np.concatenate([z, z]), np.concatenate([k, -k])
    def note(factors):
        g = np.eye(2)
        for x, q in factors: g = g @ meridian(x, q)
        if abs(g[1, 0]) < 1e-5 and abs(abs(g[0, 0])-1) < 1e-5:
            s = C.slope(g[0, 1]/g[0, 0])
            if s and s not in ((0, 0), (0, 1)): found.setdefault((len(factors),)+s, factors)
    # two meridians
    T, I = C.tree(z); w = z2 - 2/k2; r = C.reduce(w)
    for i, near in enumerate(T.query_ball_point(np.c_[r.real, r.imag], 1e-4)):
        for n in near:
            for s in (1, -1):
                if abs(s*k[I[n]] - k2[i]) < 1e-4*abs(k2[i]): note([(z2[i], k2[i]), (w[i], s*k[I[n]])])
    # three meridians: m_x m_y m_z fixes infinity if and only if m_z(infinity) = z + 1/k(z) equals (m_x m_y)^-1(infinity)
    window = max([C.L(2, p) for p in (-3, -1, 1, 3) if C.L(2, p)*C.l <= 9*(1+1e-6)] + [3*C.l])*(1+1e-6)
    T, I = C.tree(C.reduce(z2 + 1/k2)); h = abs(C.lam.imag); ys, ks = [], []
    B = int(window/h) + 2; span = window + C.l
    for b in range(-B, B+1):
        for i, q in enumerate(C.reduce(z2) + b*C.lam):
            lo = math.floor((-span - q.real)/C.l); hi = math.ceil((span + C.l - q.real)/C.l)
            ys.append(q + C.l*np.arange(lo, hi+1)); ks.append(np.full(hi-lo+1, k2[i]))
    ys, ks = np.concatenate(ys), np.concatenate(ks)
    for x, q in zip(C.reduce(z2), k2):
        d = np.abs(ys-x); near = (d <= window) & (d > 1e-6); y, r = ys[near], ks[near]
        tr = 2 - q*r*(x-y)**2; c = q*(1+r*y) + (1-q*x)*r; e = -q*r*y*y + (1-q*x)*(1-r*y)             # entries of m_x m_y
        ok = (np.abs(c) > 1e-6) & (np.abs(np.abs(tr.real)-2) + np.abs(tr.imag) > 1e-6); y, r, w = y[ok], r[ok], (-e[ok]/c[ok])
        v = C.reduce(w); dist, idx = T.query(np.c_[v.real, v.imag], k=4, distance_upper_bound=1e-4)
        for i, j in zip(*np.nonzero(np.isfinite(dist))):
            kz = k2[I[idx[i, j]]]; a, b, c3 = (x, q), (y[i], r[i]), (w[i] - 1/kz, kz)
            if parabolic(meridian(*b) @ meridian(*c3)) or parabolic(meridian(*c3) @ meridian(*a)): continue
            note([a, b, c3])
    return C, len(z), found

def twist_knots(volume):
    """exteriors of hyperbolic twist knots with volume < the given one: 1/n surgeries on one component of the Whitehead link"""
    out = []
    for n in range(1, 400):
        for e in (n, -n):
            W = snappy.Manifold('5^2_1'); W.dehn_fill((1, e), 0); W = W.filled_triangulation()
            if W.volume() > 1 and W.solution_type(enum=True) <= 2: out.append(W)
        if min(float(W.volume()) for W in out[-2:]) > volume: break
    return out

if __name__ == '__main__':
    part, parts = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
    tw = twist_knots(3.66)
    with open(sys.argv[1], 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['knot', 'cusp area', 'horoballs', 'j=2 possible', 'j=3 possible', 'twist knot', 'products found (j a p)'])
        for i in range(part, len(snappy.CensusKnots), parts):
            M = snappy.CensusKnots[i]; name = M.name(); t = 0
            for W in tw:
                if abs(W.volume()-M.volume()) < 1e-6:
                    for _ in range(20):
                        try: t = int(M.is_isometric_to(W)); break
                        except RuntimeError: M.randomize(); W.randomize()
            try: C, n, fd = search(snappy.Manifold(name))
            except Exception as e: w.writerow([name, 'FAILED', repr(e)[:80]]); f.flush(); continue
            s2 = any(C.L(1, p)*C.l <= 4*(1+1e-6) for p in (-2, 0, 2)); s3 = any(C.L(2, p)*C.l <= 9*(1+1e-6) for p in (-3, -1, 1, 3))
            w.writerow([name, '%.4f' % C.area, n, int(s2), int(s3), t, '; '.join('%d %d %d' % x for x in sorted(fd))]); f.flush()
