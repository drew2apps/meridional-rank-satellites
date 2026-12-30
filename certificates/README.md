# Certificates

`certificates.jsonl` has one line for each of 5,738 knots with 13 or 14 crossings. Each line shows that the knot has bridge number and
meridional rank equal to `bound`:

| field | meaning |
|---|---|
| `knot` | name in the table of Hoste, Thistlethwaite and Weeks |
| `bound` | 4 or 5 |
| `pd` | diagram: `[a,b,c,d]` for each crossing, the under-strand coming in and then counter-clockwise; edges are numbered 1 to 2n along the knot |
| `seeds` | `bound` edges. If their strands are coloured, the whole diagram can be coloured, so the bridge number is at most `bound` |
| `type` | how the lower bound for the meridional rank is shown, see below |

| type | knots | lower bound (Lemma 8.1 of the paper) |
|---|---|---|
| `matrix` | 2,932 | `rows`: the images of the seeds in GL₄ of the field with `q` elements. They differ from 1 by matrices of rank one whose images span the space |
| `cover` | 2,800 | `images`: the seeds as permutations of N points; the branched cover has first homology of rank at least `h` over the field with `p` elements |
| `tower` | 6 | `images`: permutations of 6d points in 6 blocks. They show that the branched cover with 6 sheets has a group that is not cyclic |

`check.py` checks every line and writes `result.csv`. It also gives a lower bound for the genus (half the breadth of the Alexander
polynomial modulo 1000003) and proves that the knot is hyperbolic. It was written separately from the programs that found the
certificates. Those are not included, because they are not needed for the check.

5,736 knots pass everything. The other two, 13n_4587 and 13n_4639, have b = mr = 4 but are not hyperbolic, so they are not in Table 2 of the paper.

`summary.py` counts the rows of Table 2 of the paper from `result.csv` and lists the 42 knots for which Theorem C needs Theorem B
(`summary.txt`). `check_names.py` compares each diagram with the manifold that SnapPy stores under the same name. The diagrams themselves come
from SnapPy's copy of the table. `check_rejected.py` changes certificates and tests that `check.py` rejects them.

## Two examples

**13a_69, b = mr = 4.** `"seeds":[1,3,16,21], "q":3, "rows":[[0,2,0,2],[1,0,0,0],[0,0,0,2],[1,0,1,0]]`. Colour the strands that contain the edges 1, 3, 16, 21;
the colours spread over the whole diagram, so b ≤ 4. Seed number i is sent to the matrix 1 + eᵢ·rᵢ over the field with 3 elements, where eᵢ is
the i-th unit column and rᵢ the i-th row in `rows`. Spreading these matrices over the diagram gives no contradiction at any crossing, so this
is a representation of the knot group. The matrices minus 1 have the images spanned by e₁, e₂, e₃, e₄, which span the space. So mr ≥ 4.

**14a_1975, b = mr = 5.** `"seeds":[1,3,15,25,21], "p":2, "h":3, "images":[[1,0,3,2,4,5,6,7],[0,4,2,5,1,3,6,7],[0,1,5,3,4,2,7,6],[0,4,2,5,1,3,6,7],[0,1,4,6,2,5,3,7]]`.
The five seeds colour the diagram, so b ≤ 5. The images are permutations of 8 points (0 to 7), each with 6 cycles, so k = 2. They satisfy all relations
and generate a transitive group. The branched cover has first homology of rank at least 3 over the field with 2 elements. So 2·mr ≥ 7 + 3, and mr ≥ 5.

**What is trusted.** Python and python-flint. For hyperbolicity also SnapPy's triangulation of the exterior and its gluing equations;
SnapPy's numerical solution is only a starting point, and an interval Newton step proves that an exact solution exists nearby.
