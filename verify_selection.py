#!/usr/bin/env python3
"""Exact rational check for selecting three contacts. Requires Python 3.8+."""
from itertools import combinations_with_replacement
from math import isqrt

# Table in thousandths. The last interval includes its right endpoint.
cuts = [200, 250, 300, 345, 375, 1000]
ordinary = [310, 365, 420, 470]
large = [380, 430, 480, 500, 530]
M = 10**6
C = M // 1000
K = 1550*C
D = 2*M + K


def dot(c, L):
    return sum(x*y for x, y in zip(c, L))


def ratio(a, b):
    """A lower bound in millionths, requiring a positive numerator."""
    if a <= 0:
        return 0
    if b <= 0:
        return 2*M
    return min(2*M, M*a//b)


def verify_counts(labels, m, required):
    # Only nonempty groups following the maximum are stored. Their labels
    # start at 0. H here is the position of the last occupied group.
    # In the sign test it must have label 4, the fifth interval.
    # m gives their cardinalities, preceded by a 1 for h.
    lower = [400*C]+[cuts[i]*C for i in labels]
    upper = [M]+[cuts[i+1]*C for i in labels]
    R = range(1, len(m))
    H = len(m)-1

    def threshold(i, j):
        a, b = sorted([labels[i-1], labels[j-1]])
        return (ordinary if b < len(ordinary) else large)[a]*C

    def visit(L, U):
        # Each coordinate is a total mass scaled by M. Eliminate some
        # infeasible points using the sum bounds and X_H <= m_H h.
        for _ in range(3):
            L[0] = max(L[0], L[H]//m[H])
            U[H] = min(U[H], U[0]*m[H])
            lo = required-sum(U)
            hi = 4*M-sum(L)
            L, U = ([max(x, y+lo) for x, y in zip(L, U)],
                    [min(y, x+hi) for x, y in zip(L, U)])
            if any(x > y for x, y in zip(L, U)):
                return 1
        s, t = max(sum(L), required), min(sum(U), 4*M)
        if s > t:
            return 1

        def bound(i, x, v=L[0]):
            # x and v are lower bounds for the weight (or mean)
            # in bin i and the anchor weight, respectively.
            row = [large[labels[i-1]]*C] + [threshold(i, j) for j in R]
            N = dot(row, L)-2*M*M+(M-row[i])*x+(M-row[0])*v
            B = M*(t+K)-D*(v+x)
            return ratio(N, B)

        A = [M]+[bound(i, L[i]//m[i]) for i in R]
        deficit = M*M-dot(A, L)
        if deficit < 0:
            return 1

        def exclude_by_signs():
            if labels[-1] != len(large)-1 or m[H] < 2:
                return False
            r = min(m[H], 3)
            ell = (L[H]-(r-1)*U[0])//(m[H]-r+1)
            if ell < 400*C:
                return False
            # The average of any two selected weights is at least mu.
            # Both arguments enter N_H and D only through their sum.
            mu = (L[H]-(r-2)*U[0])//(m[H]-r+2)
            d = bound(H, mu, mu)
            if 9*d <= M:
                return False
            # Rule out any positive triangle on the anchor and two
            # members of the selected set of r contacts.
            E = 3*d+K*d*isqrt(M*d)//(M*M)-large[-1]*C
            # Dmax and deficit are scaled by M^2, E, d and ell by M.
            Dmax = M*(t+K)-D*(L[0]+ell)
            if E <= 0 or 2*ell*ell*E*M <= (Dmax-2*M*ell)*deficit:
                return False
            if r == 3:
                return True
            # Apply the frame identity on the three normals and their sum.
            row = [M+2*d]
            row.extend(4*bound(i, L[i]//m[i], ell) for i in range(1, H))
            row.append(M+2*d)
            return dot(row, L) > 6*M*(M-isqrt(M*d))

        if exclude_by_signs():
            return 1
        # Cover the remaining closed box by two closed subboxes.
        j = max(range(len(m)), key=lambda k: (U[k]-L[k])*(3 if k == 0 else 1))
        mid = (L[j]+U[j])//2
        if not L[j] < mid < U[j]:
            raise ValueError((labels, m, L, U))
        V, W = U.copy(), L.copy()
        V[j] = W[j] = mid
        return 1 + visit(L.copy(), V) + visit(W, U.copy())

    L = [x*n for x, n in zip(lower, m)]
    U = [x*n for x, n in zip(upper, m)]
    if sum(L) > 4*M or sum(U) < required:
        return 0
    return visit(L, U)


def verify():
    assert M % 1000 == 0
    assert len(ordinary) + 1 == len(large) == len(cuts) - 1
    assert all(0 < a <= 1000 for a in large+ordinary)
    for n in range(3, 11):
        required = 4*M-(10-n)*cuts[0]*C
        cases = boxes = 0
        for bins in combinations_with_replacement(range(len(large)), n-1):
            labels = sorted(set(bins))
            m = [1]+[bins.count(i) for i in labels]
            k = verify_counts(labels, m, required)
            cases += int(k > 0)
            boxes += k
        print(n, cases, boxes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    verify()
    print("All weight intervals verified.")
