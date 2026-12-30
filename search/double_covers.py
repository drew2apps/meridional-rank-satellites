#!/usr/bin/env python3
"""The double branched covers of the 30 knots with b = mr = 5 (Section 8 of the paper).

usage: python3 search/double_covers.py certificates/certificates.jsonl result.csv

SnapPy builds a triangulation of the double branched cover; Regina simplifies it and recognises its combinatorial
structure. This uses no floating-point numbers. All 30 covers are Seifert fibred over the sphere with exceptional fibres of
multiplicities 2, 3, 3, 3, 3. The order of H_1 is compared with the determinant of the knot, which is computed separately.
"""
import csv, json, os, sys, warnings
warnings.filterwarnings('ignore')
import regina, snappy
from flint import fmpz_mat
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certificates'))
from check import diagram

def determinant(pd):
    _, ns, cr = diagram(pd); M = [[0]*ns for _ in cr]
    for r, (o, u, v, f) in zip(M, cr): r[o] += 2; r[u] -= 1; r[v] -= 1
    return abs(int(fmpz_mat([r[:-1] for r in M[:-1]]).det()))

if __name__ == '__main__':
    with open(sys.argv[2], 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['knot', 'determinant', 'base', 'multiplicities'])
        for line in open(sys.argv[1]):
            c = json.loads(line)
            if c['bound'] != 5: continue
            M = snappy.Link([tuple(x-1 for x in t) for t in c['pd']]).exterior(); M.dehn_fill((2, 0))
            (D,) = [N for N in M.covers(2, cover_type='cyclic')]; F = D.filled_triangulation(); found = None
            for _ in range(500):
                T = regina.Triangulation3(F._to_string()); T.intelligentSimplify(); s = regina.StandardTriangulation.recognise(T)
                found = s.manifold() if s else None
                if isinstance(found, regina.SFSpace): break
                F.randomize()
            assert isinstance(found, regina.SFSpace), c['knot']
            assert found.baseGenus() == 0 and found.baseOrientable() and found.punctures() == 0 and found.reflectors() == 0
            d = determinant(c['pd']); h = 1; H = found.homology(); assert H.rank() == 0
            for i in range(H.countInvariantFactors()): h *= int(str(H.invariantFactor(i)))
            assert h == d, (c['knot'], h, d)
            w.writerow([c['knot'], d, 'S2', ' '.join(str(m) for m in sorted(found.fibre(i).alpha for i in range(found.fibreCount())))]); f.flush()
