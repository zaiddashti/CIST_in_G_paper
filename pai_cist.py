"""
Baseline: the dual-CIST of Pai, Yang, Chen and Chang,
"Configuring protection routing via completely independent spanning trees
in dense Gaussian on-chip networks", IEEE TNSE 9(2):932-946, 2022.
"""

from __future__ import annotations
import argparse
from typing import Dict, List, Set, Tuple
from lring_cist import DenseGaussian, adjacency, bfs, center_depth_diameter

Edge = Tuple[int, int]


def _segments_odd(k: int):
    return [list(range(2 * k * l + 1, 2 * k * (l + 1) + 1)) for l in range(k + 1)]


def partners_odd(k: int) -> List[Dict[int, int]]:
    n = 2 * k * k + 2 * k + 1
    d = 2 * k + 1
    w = [2 * k * k, 2 * k * k + 2 * k]
    out = []

    for i in (0, 1):
        segs = _segments_odd(k)
        if i == 0:
            segs[k] = segs[k] + [n]         
        else:
            segs[0] = [0] + segs[0]        
        cls = {}                         

        for l, S in enumerate(segs):
            for t, j in enumerate(S):
                cls[j % n] = (l % 2, t == 0, t == len(S) - 1)

        p = {}
        for j, (par, rear, front) in cls.items():
            if j == w[i] % n:
                continue
            mine = (par == i)                 
            if mine and not front:
                q = j + 1
            elif mine and front:
                q = j + d
            elif rear:
                q = j - 1
            else:
                q = j - d
            p[j] = q % n

        out.append(p)

    return out


def partners_even(k: int) -> List[Dict[int, int]]:
    n = 2 * k * k + 2 * k + 1
    d = 2 * k + 1
    segs = [list(range(-k - 1, k + 2))]

    for l in range(1, k):
        a = (2 * k + 2) * (l - 1) + k + 2
        segs.append(list(range(a, a + 2 * k + 2)))

    w0, w1 = -(k + 2), -(k + 1)

    p0 = {}
    S0 = segs[0]
    up = set([-k - 1, -k]) | set(range(0, k - 1))
    down = set(range(-k + 2, 0)) | {k, k + 1}

    for j in S0:
        if j in up:
            q = j + 1
        elif j in down:
            q = j - 1
        elif j == -k + 1:
            q = j + d
        elif j == k - 1:
            q = j - d
        else:
            raise AssertionError(j)
        p0[j] = q

    for l in range(1, k):
        S = segs[l]
        rear, rear2, front2, front = S[0], S[1], S[-2], S[-1]
        if l % 2 == 0:
            for j in S:
                p0[j] = j + 1 if j == rear else (j + d if j == rear2 else j - 1)
        else:
            Sp = S[2:-2]
            assert len(Sp) == 2 * k - 2
            for ii, j in enumerate(Sp):
                qq, r = ii // (k - 1), (-(l + ii)) % (k - 1)
                forward = (qq == 0 and r == 0) or (r != 0 and r % 2 == 1)
                p0[j] = j + d if forward else j - d
            for j in (rear, front):
                p0[j] = j + d
            p0[rear2] = rear2 - 1
            p0[front2] = front2 + 1

    p1 = {}
    plus = set(range(-k, 1, 2)) | set(range(1, k + 2, 2))
    minus = set(range(-k + 1, 0, 2)) | set(range(2, k + 1, 2))
    for j in S0:
        if j == w1:
            continue
        if j in plus:
            p1[j] = j + d
        elif j in minus:
            p1[j] = j - d
        else:
            raise AssertionError(j)
        
    for l in range(1, k):
        S = segs[l]
        rear, rear2, front = S[0], S[1], S[-1]
        if l % 2 == 1:
            for j in S:
                p1[j] = j + 1 if j == front else (j + d if j == rear2 else j - 1)
        else:
            Sp = S[1:-1]
            assert len(Sp) == 2 * k
            for ii, j in enumerate(Sp):
                r = (-(l + ii)) % k
                qq = (l + ii + r) // k - 2
                if r == 0:
                    forward = qq < 0
                elif r % 2 == 1:
                    forward = qq != 0
                else:
                    forward = qq == 0
                p1[j] = j + d if forward else j - d
            for j in (rear, front):
                p1[j] = j + d

    p0 = {j % n: q % n for j, q in p0.items()}
    del p0[w0 % n]

    return [p0, {j % n: q % n for j, q in p1.items()}]


def build_pai(net: DenseGaussian) -> List[Set[Edge]]:
    k, n = net.k, net.n
    if k < 3:
        raise ValueError("implemented for k >= 3")
    
    psi = {}
    for idx, (x, y) in enumerate(net.coords):
        psi[(k * x + (k + 1) * y) % n] = idx

    cyc = [psi[(j * k) % n] for j in range(n)]         
    parts = partners_odd(k) if k % 2 else partners_even(k)
    nbrs = [set(a) for a in net.adj]
    trees = []

    for p in parts:
        T = set()
        for j, q in p.items():
            u, v = cyc[j], cyc[q]
            if v not in nbrs[u]:
                raise RuntimeError(f"k={k}: partner of v_{j} is not adjacent")
            T.add((min(u, v), max(u, v)))
        trees.append(T)

    return trees


def certify_cist(net: DenseGaussian, trees: List[Set[Edge]]) -> None:
    n = net.n
    graph_edges = {(min(u, w), max(u, w)) for u in range(n) for w in net.adj[u]}
    inner = []

    for j, T in enumerate(trees):
        if len(T) != n - 1 or not T <= graph_edges:
            raise RuntimeError(f"T{j}: wrong edge set ({len(T)} edges)")
        adj = adjacency(n, T)
        if min(bfs(adj, 0)) < 0:
            raise RuntimeError(f"T{j} is not connected")
        inner.append({v for v in range(n) if len(adj[v]) > 1})

    for a in range(len(trees)):
        for b in range(a + 1, len(trees)):
            if trees[a] & trees[b]:
                raise RuntimeError("trees share an edge")
            if inner[a] & inner[b]:
                raise RuntimeError("trees share an inner vertex")


def construct_pai(k: int):
    net = DenseGaussian(k)
    trees = build_pai(net)
    certify_cist(net, trees)
    stats = [center_depth_diameter(net.n, T) for T in trees]

    return net, trees, stats


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Pai et al. (2022) dual-CIST baseline")
    ap.add_argument("--range", type=int, nargs=2, default=(3, 30))
    args = ap.parse_args()
    
    print(f"{'k':>3} {'n':>6} {'d(T0)':>6} {'d(T1)':>6} {'D(T0)':>6} {'D(T1)':>6}")

    for k in range(args.range[0], args.range[1] + 1):
        net, trees, stats = construct_pai(k)
        (_, d0, D0), (_, d1, D1) = stats
        print(f"{k:>3} {net.n:>6} {d0:>6} {d1:>6} {D0:>6} {D1:>6}", flush=True)