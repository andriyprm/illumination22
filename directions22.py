"""Numerical construction for a 4-dimensional John decomposition.

Use 'python3 directions22.py' for the cube, or pass a JSON file with keys
'normals' (m rows of length four) and 'weights' (m positive numbers).
The input must be in John position and already reduced to 4 <= m <= 10.
This floating-point illustration is separate from the exact proof.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np


# Round inputs within this tolerance of a table breakpoint, to allow
# small roundoff errors in a numerical John decomposition.
TOL = 1.e-12


def threshold(weights):
    x, y, z = sorted(weights, reverse=True)
    if x < .4-TOL or z < .2-TOL:
        return -1.
    row = (.38, .43, .48, .50, .53) if y >= .375-TOL else (.31, .365, .42, .47)
    j = sum(z >= a-TOL for a in (.25, .30, .345, .375))
    return row[j]


def select(normals, weights):
    best = 0.
    hit = None
    for indices in itertools.combinations(range(len(weights)), 3):
        limit = threshold(weights[list(indices)])
        if limit < 0:
            continue
        for order in itertools.permutations(indices):
            U = normals[list(order)].copy()
            a, b, c = (U @ U.T)[np.triu_indices(3, 1)]
            if abs(a) < abs(b) or abs(b) < abs(c):
                continue
            score = a*a + b*b + c*c + 1.55*a*b*c
            gap = limit - score
            if gap > best:
                best = gap
                U[1] *= -1 if a < 0 else 1
                U[2] *= -1 if b < 0 else 1
                hit = order, U, weights[list(order)], float(score)
            break
    if hit is None:
        raise ValueError("No eligible triple. Check the input and its precision.")
    return hit


def record(gram, weights, filename):
    a, b, c = gram[np.triu_indices(3, 1)]
    prefixes = []
    for n in (32, 64, 128, 256, 512, 1024):
        k = int(n*c) if c >= 0 else -1-int(n*abs(c))
        prefixes.append(f"{n} {int(n*a)} {int(n*b)} {k} ".encode("ascii"))
    prefixes = tuple(prefixes)
    with open(filename, "rb") as data:
        for line in data:
            if not line.startswith(prefixes):
                continue
            row = np.array(line.split(), dtype=np.int64)
            if np.any(row[4:7] / 1000. > weights+TOL):
                continue
            C = row[10:19].reshape(3, 3) / 1.e6
            labels = row[19:].reshape(11, 4) / 1.e6
            return row[:4].tolist(), C, labels
    raise ValueError("No matching record. Check the frame and certificate.")


def directions(normals, weights, filename=Path(__file__).with_name("covers22.txt")):
    U = np.array(normals, dtype=float)
    w = np.array(weights, dtype=float)
    if w.ndim != 1 or not (4 <= len(w) <= 10) or U.shape != (len(w), 4):
        raise ValueError("Expected 4 to 10 normals with matching weights.")
    if not np.all(np.isfinite(w)) or not np.all(np.isfinite(U)) or np.min(w) <= 0:
        raise ValueError("Expected finite normals and positive finite weights.")
    if (np.max(np.abs(np.sum(U**2, axis=1) - 1)) > 1.e-10 or
            np.max(np.abs((U.T*w)@U - np.eye(4))) > 1.e-10):
        raise ValueError("Input is not a decomposition by unit vectors.")
    selected, U, ordered_weights, score = select(U, w)
    gram = U @ U.T
    key, C, labels = record(gram, ordered_weights, filename)
    A = np.linalg.inv(C)
    eigen, Q = np.linalg.eigh(A @ gram @ A.T)
    S = (Q * np.sqrt(eigen)) @ Q.T
    O3 = np.linalg.solve(C @ S, U)
    last = np.linalg.svd(O3, full_matrices=True)[2][-1]
    if last[np.argmax(abs(last))] < 0:
        last = -last
    O = np.vstack([O3, last])
    if np.max(abs(O@O.T - np.eye(4))) > 1.e-10:
        raise ArithmeticError("Alignment failed.")
    lines = (labels / np.linalg.norm(labels, axis=1)[:, None]) @ O
    return {"indices_one_based": [i+1 for i in selected],
            "weights": ordered_weights.tolist(), "score": score, "box": key,
            "directions": np.vstack([lines, -lines]).tolist()}


if __name__ == "__main__":
    if len(sys.argv) == 1:
        frame = dict(normals=np.eye(4), weights=np.ones(4))
    elif len(sys.argv) == 2:
        frame = json.loads(Path(sys.argv[1]).read_text())
    else:
        raise SystemExit("Usage: python3 directions22.py [frame.json]")
    print(json.dumps(directions(frame["normals"], frame["weights"]), indent=2))
