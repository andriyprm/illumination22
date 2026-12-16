"""Independent verification of the 22-direction covering certificates.

Uses Python 3.9+, NumPy and SciPy. Example with four worker processes:
    python check_cover22_alt.py covers22.txt --workers 4

All verifications are exact integer calculations. Qhull only proposes
vertex bases. Exact checks certify each accepted vertex and completeness
of the list. The subdivision audit uses every permutation of each table
row in the signed-triangle selection lemma, including dominated rows.
"""
import argparse
import hashlib
import os
from collections import Counter
from functools import lru_cache
from itertools import combinations, islice, permutations, product
from math import isqrt
from multiprocessing import Pool
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.spatial import ConvexHull

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

R = 10**6
GAP = 40                       # squared radius alpha = 1 - GAP / R
LABELS = 22
CAP = 28
GRIDS = tuple(32 << j for j in range(8))
TABLE = (
    (310, (400, 200, 200)),
    (365, (400, 250, 250)),
    (420, (400, 300, 300)),
    (470, (400, 345, 345)),
    (380, (400, 375, 200)),
    (430, (400, 375, 250)),
    (480, (400, 375, 300)),
    (500, (400, 375, 345)),
    (530, (400, 375, 375)),
)
PROFILES = sorted({(limit, p) for limit, row in TABLE for p in permutations(row)})
assert len(PROFILES) == 39
REQUIRED = [sum(1 << b for b, (limit, p) in enumerate(PROFILES) if limit >= score)
            for score in range(531)]


@lru_cache(maxsize=1024)
def covered(weights):
    """Return the bit mask of all profiles implying these lower weights."""
    return sum(1 << b for b, (_, p) in enumerate(PROFILES)
               if all(v >= w for v, w in zip(p, weights)))


def required(key):
    """All ordered weight profiles that can occur in this box.

    Write F = a^2+b^2-(31ab/40)^2+(c+31ab/40)^2. For c<0 put
    q=-c and clip 31ab/40 to the interval [(-k-1)/n,-k/n]. Since
    (-k-1)/n <= b, the minimizing q is <= b. The minimized F is
    nondecreasing in b (2b-1.55*a*q >= 0), and in a for b<=a
    (2a-1.55*b*q >= 0). Decrease b to j/n then a to i/n.
    For c>=0 the same monotonicity follows directly. The squared
    distance to the interval gives the final term below.
    """
    n, i, j, k = key
    z = 31*i*j
    distance = max(0, 40*n*k + z, -40*n*(k+1) - z)
    numerator = (40*n)**2 * (i*i + j*j) - z*z + distance**2
    denominator = (40*n*n)**2
    score = (1000*numerator + denominator - 1)//denominator
    return 0 if score > 530 else REQUIRED[score]


def check_tree(masks):
    """Check every ordered profile separately, allowing ancestor records.

    An entry at a box can certify any subset of its required profiles.
    Once their union with inherited entries covers every required bit,
    all actual triples in the box are covered. Otherwise check each
    child. The closed children with the stated index ordering suffice
    also on boundaries, by choosing floor(n*a), floor(n*b) and
    floor(n*c) for c>=0 or -1-floor(n*abs(c)) for c<0 at every level.
    """
    visited = Counter()

    def visit(n, i, j, k, inherited):
        if j > i or k > j or k < -1-j:
            return
        key = (n, i, j, k)
        need = required(key)
        if not need:
            return
        visited[n] += 1
        available = inherited | masks.get(key, 0)
        missing = need & ~available
        if not missing:
            return
        if n == GRIDS[-1]:
            b = (missing & -missing).bit_length()-1
            raise ValueError(("uncovered profile", key, PROFILES[b]))
        for a, b, c in product((0, 1), repeat=3):
            visit(2*n, 2*i+a, 2*j+b, 2*k+c, available)

    for i in range(3*GRIDS[0]//4):
        for j in range(i+1):
            for k in range(-1-j, j+1):
                visit(GRIDS[0], i, j, k, 0)
    print("Tree nodes visited by grid", sorted(visited.items()))


def solve(rows):
    """Bareiss elimination. The last column of each row is the RHS.

    Return homogeneous coordinates with positive denominator. Return
    None if the square coefficient matrix is singular.
    """
    u = [list(row) for row in rows]
    n = len(u)
    previous = 1
    for j in range(n - 1):
        if not u[j][j]:
            for k in range(j + 1, n):
                if u[k][j]:
                    u[j], u[k] = u[k], u[j]
                    break
            else:
                return None
        lead = u[j]
        pivot = lead[j]
        for k in range(j + 1, n):
            row = u[k]
            for h in range(j + 1, n + 1):
                row[h], rem = divmod(pivot * row[h] - row[j] * lead[h], previous)
                assert rem == 0
        previous = pivot
    d = abs(u[-1][-2])
    if not d:
        return None
    p = [d] * (n + 1)
    for j in range(n - 1, -1, -1):
        row = u[j]
        value = row[n] * d
        for h in range(j + 1, n):
            value -= row[h] * p[h]
        p[j], rem = divmod(value, row[j])
        assert rem == 0
    return tuple(p)


@lru_cache(maxsize=256)
def check_perturbation(key, C, delta):
    """Use the integer Gram adjugate and a lower bound on sqrt(1-rho)."""
    n, i, j, k = key
    # mid / (2n) is the Gram matrix at the center of this box.
    mid = ((2*n, 2*i+1, 2*j+1), (2*i+1, 2*n, 2*k+1), (2*j+1, 2*k+1, 2*n))
    M = [[sum(x*y for x, y in zip(a, b)) for b in C] for a in C]
    for a in range(3):
        assert M[a][a] <= R**2
        for b in range(3):
            assert abs(2*n*M[a][b] - R**2*mid[a][b]) <= 8*n*R
    # T = adj(M). Cyclic indexing incorporates the cofactor signs.
    T = [[M[(a+1)%3][(b+1)%3] * M[(a+2)%3][(b+2)%3]
          - M[(a+1)%3][(b+2)%3] * M[(a+2)%3][(b+1)%3]
          for b in range(3)] for a in range(3)]
    D = sum(x*y for x, y in zip(M[0], T[0]))
    assert D > 0
    assert all(sum(M[a][h]*T[h][b] for h in range(3)) == D*(a == b)
               for a in range(3) for b in range(3))
    # The entrywise absolute inverse of the nominal Gram is R^2 B/D.
    B = [[abs(x) for x in row] for row in T]
    den = n * D
    num = R * (R + 12*n) * max(map(sum, B))
    assert 0 < num < den           # rho = num / den
    scale = 2**96
    lower = isqrt((den - num) * scale**2 // den)
    for a in range(3):
        assert 0 < delta[a] <= R
        # e/(2nR) is the row of entrywise Gram errors, and z/(4n^2 D)
        # bounds its quadratic form with the absolute inverse.
        e = [8*n + R*(a != b) for b in range(3)]
        z = sum(e[h]*e[l]*B[h][l] for h in range(3) for l in range(3))
        assert (scale*R)**2*z <= 4*n*n*D*(delta[a]*(scale+lower))**2


def graph(rows):
    """Certify every non-apex vertex and all edges having a tight label.

    The labels span R^4, so the apex is the unique point at height zero.
    The cap and the labels also make the polytope bounded. We verify that
    every accepted non-apex vertex has exactly five independent tight
    inequalities. Each such vertex has five incident edges, one for each
    subset of four. If the subset consists only of labels, its common
    face is a segment to the apex. Otherwise match to another certified
    vertex sharing the four. The common equations are independent, so
    two vertices certify the entire edge.

    This accounts for every edge incident on any certified vertex.
    A generic small perturbation of height gives a linear functional
    uniquely minimized at the apex and distinct on all vertices. Every
    nonmaximal vertex has an increasing incident edge. Thus the vertex
    graph remains connected after deletion of the apex and a nonempty
    collection closed under all such adjacencies is complete.
    """
    assert any(solve([row[:4] + (1,) for row in group]) is not None
               for group in combinations(rows[:LABELS:2], 4))
    # Translate to the interior point (0,0,0,0,0.8) and take the polar.
    z = np.array(rows, dtype=np.float64)
    dual = z[:, :5] / (z[:, 5] - 0.8*z[:, 4])[:, None]
    hull = ConvexHull(dual)
    vertices = [(0, 0, 0, 0, 0, 1)]
    seen = set()
    unmatched = {}
    edges = []

    # Reflection (x,t) -> (-x,t) exchanges rows 2i and 2i+1 and fixes
    # the cap. Insert both vertices for each solve. Audit every adjacency
    # but keep one edge per reflected pair for the cut tests, since both
    # G and H are invariant. The smallest tight label has even index on
    # exactly one edge of the pair.
    positive = rows[1:CAP:2]

    def attach(ids, vertex):
        for j in range(5):
            face = ids[:j] + ids[j+1:]
            if face[-1] < LABELS:
                if face[0] % 2 == 0:
                    edges.append((vertex, 0))
            elif face in unmatched:
                other = unmatched.pop(face)
                if face[0] < LABELS and face[0] % 2 == 0:
                    edges.append((vertex, other))
            else:
                unmatched[face] = vertex

    def add(ids):
        if ids in seen:
            return False
        seen.add(ids)
        p = solve([rows[h] for h in ids])
        if p is None:
            return False
        x, y, z, u, t, d = p
        assert d > 0
        if t <= 0 or 10*t > 19*d:
            return False
        active = []
        for h, (a, b, c, f, g, rhs) in enumerate(positive):
            val = a*x + b*y + c*z + f*u
            span = rhs*d - g*t
            if abs(val) > span:
                return False
            if abs(val) == span:
                active.append(2*h + (val > 0))
        if 10*t == 19*d:
            active.append(CAP)
        assert tuple(active) == ids
        partner = tuple(h ^ 1 if h != CAP else h for h in ids)
        assert partner not in seen
        seen.add(partner)
        index = len(vertices)
        vertices.extend((p, (-x, -y, -z, -u, t, d)))
        attach(ids, index)
        attach(partner, index+1)
        return True

    for simplex in hull.simplices.tolist():
        if max(simplex) >= LABELS:
            add(tuple(sorted(simplex)))
    assert len(vertices) > 1

    # Recover any candidate omitted by the floating-point proposal.
    # Failure to certify an endpoint for every edge is fatal.
    while unmatched:
        face = next(iter(unmatched))
        for h in range(len(rows)):
            if h not in face and add(tuple(sorted(face + (h,)))):
                break
        else:
            raise ArithmeticError(("unpaired edge", face))
    return vertices, edges


def check_geometry(C, V, weights, delta):
    assert all(0 < sum(x*x for x in v) <= R*R for v in V)
    # Rows specify (normal, RHS) in the convention normal . (x,t) <= RHS.
    rows = [tuple(s*x for x in v) + (-R, 0) for v in V for s in (-1, 1)]
    for u, e in zip(C, delta):
        span = R + (1733*e + 999)//1000
        rows.extend(tuple(s*x for x in u) + (0, 0, span) for s in (-1, 1))
    rows.append((0, 0, 0, 0, 10, 19))
    vertices, edges = graph(rows)

    # The convex cone ||x|| <= 3t contains all vertices, hence the polytope.
    # Any point of the label cone scales down into the polytope, so the
    # same inequality holds on the entire label cone.
    for x, y, z, u, t, d in vertices:
        assert x*x + y*y + z*z + u*u <= 9*t*t

    # Homogeneous cut and objective, scaled by 1000 R^2 and R, respectively.
    coefficient = sum(w*R*(R-4*e) for w, e in zip(weights, delta))
    strips = tuple(zip(weights, C))

    def forms(p):
        x, y, z, u, t, d = p
        tt, dd = t*t, d*d
        obj = R*(x*x + y*y + z*z + u*u - tt - dd) + GAP*dd
        slab = 0
        for w, (i, j, k) in strips:
            dot = i*x + j*y + k*z
            slab += w*dot*dot
        cut = 1000*R*(R*(tt - 3*dd) - GAP*dd) + coefficient*dd - slab
        assert cut > 0 or obj < 0, (p, obj, cut)
        return cut, obj

    vals = [forms(vertices[0])]
    for j in range(1, len(vertices), 2):
        v = forms(vertices[j])
        vals.extend((v, v))
    assert all(h != 0 for h, g in vals)
    crossings = 0
    for i, j in edges:
        hi, gi = vals[i]
        hj, gj = vals[j]
        if not (hi < 0 < hj or hj < 0 < hi):
            continue
        crossings += 2
        if gi < 0 and gj < 0:
            continue
        p, q = (vertices[i], vertices[j]) if hi < 0 else (vertices[j], vertices[i])
        # H changes sign once, from negative to positive. Seek a point
        # m with H(m)>=0 and G(m)<0. Convexity of G on the common label
        # hyperplane then proves G<0 at the crossing. Rescale to equal
        # denominators and bisect using exact dyadic fractions.
        if p[-1] != q[-1]:
            p, q = tuple(r*q[-1] for r in p), tuple(r*p[-1] for r in q)
        k = 1
        for digits in range(1, 129):
            l = (1 << digits) - k
            m = tuple(l*r + k*s for r, s in zip(p, q))
            hm, gm = forms(m)
            if hm >= 0 and gm < 0:
                break
            k = 2*k + (1 if hm < 0 else -1)
        else:
            raise ArithmeticError(("uncertified crossing", p, q))
    return len(vertices), sum(h <= 0 for h, g in vals), crossings


def check_batch(batch):
    start, lines = batch
    result = []
    for line_no, line in enumerate(lines, start):
        try:
            row = tuple(map(int, line.split()))
            assert len(row) == 63
            key, weights, delta = row[:4], row[4:7], row[7:10]
            n, i, j, k = key
            assert n in GRIDS and 0 <= j <= i < 3*n//4 and -1-j <= k <= j
            assert all(0 <= w <= 400 for w in weights)
            mask = covered(weights)
            assert mask & required(key)
            C = tuple(row[h:h+3] for h in range(10, 19, 3))
            V = tuple(row[h:h+4] for h in range(19, 63, 4))
            check_perturbation(key, C, delta)
            counts = check_geometry(C, V, weights, delta)
            result.append((key, mask, counts))
        except Exception as exc:
            raise ValueError(("certificate row", line_no, line[:64])) from exc
    return result


def batches(filename, digest):
    with open(filename, "rb") as source:
        start = 1
        while True:
            lines = tuple(islice(source, 64))
            if not lines:
                break
            digest.update(b"".join(lines))
            yield start, lines
            start += len(lines)


def consume(verified):
    masks = {}
    records = Counter()
    vertices = inside = crossings = count = 0
    for batch in verified:
        for key, mask, (v, h, c) in batch:
            masks[key] = masks.get(key, 0) | mask
            records[key[0]] += 1
            vertices += v
            inside += h
            crossings += c
            count += 1
            if count % 10000 == 0:
                print("Checked", count, "records", flush=True)
    print("Records by grid", sorted(records.items()))
    print("Records, vertices, vertices inside the cut, crossings")
    print(count, vertices, inside, crossings, flush=True)
    check_tree(masks)
    print("Verified the complete subdivision and all", count, "records.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    digest = hashlib.sha256()
    jobs = batches(args.file, digest)
    if args.workers == 1:
        consume(map(check_batch, jobs))
    else:
        with Pool(args.workers) as pool:
            consume(pool.imap_unordered(check_batch, jobs))
    print("SHA-256", digest.hexdigest())


if __name__ == "__main__":
    main()
