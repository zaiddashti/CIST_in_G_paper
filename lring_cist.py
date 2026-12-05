"""
Closed-form construction of two symmetric CISTs in the dense Gaussian
network G_{k+(k+1)i} with centered depth ~ 3k/2.

Coordinates are the canonical representatives x+yi with |x|+|y| <= k.
R(x,y) = (-y,x) is the quarter rotation and m(x,y) = max(|x|,|y|).

Ownership ("axis spines + alternating L-rings").  For v != 0 let

    sector A = {x >= 1, y >= 0} U {x <= -1, y <= 0}   (= D U -D)
    sector B = {x <= 0, y >= 1} U {x >= 0, y <= -1}   (= R(A))

and put

    v in I1  <=>  (v in A and (y == 0 or m(v) = k+1 (mod 2)))
               or (v in B and  x != 0 and m(v) = k   (mod 2)),
    I2 = R(I1) = V \ (I1 U {0}).

So I1 contains the whole horizontal axis (the spine), I2 the whole
vertical axis, and every other node lies on an L-shaped ring
{max(|x|,|y|) = m} quarter whose owner alternates with m.  G[I1] and
G[I2] are induced trees with k(k+1) nodes each; the origin is the unique
common leaf.

Leaf attachment (closed form, no search).  An I2 node v = (x,y) with
y > 0 becomes a leaf of T1 through the edge v -> v + d(v):

    x = 0:          east if y != k (mod 2), else west
    |x| > y:        east
    y > |x|:        south if x > 0, else north
    |x| = y:        east  if x > 0, else north

I2 nodes with y < 0 use the point reflection d(-v) = -d(v), the origin
attaches to 1+0i, and T2 = R(T1).

Centered depth and diameter, for every k >= 1:

    d(T1) = d(T2) = ceil(3k/2) + 1 - [k = 1 (mod 4)]
    diam(T1) = diam(T2) = 2 d - 1

Everything (ownership, leaf rule, certification, centre search) is O(n),
n = 2k^2 + 2k + 1.  Standard library only.
"""

from __future__ import annotations
import argparse
import csv
from collections import deque
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

Coordinate = Tuple[int, int]
Edge = Tuple[int, int]

DIRECTIONS: Tuple[Coordinate, ...] = ((1, 0), (0, 1), (-1, 0), (0, -1))


# ---------------------------------------------------------------------------
# Network
# ---------------------------------------------------------------------------

def canonical(k: int, x: int, y: int) -> Coordinate:
    a, b = k, k + 1
    n = a * a + b * b
    qa0 = (x * a + y * b) // n
    qb0 = (y * a - x * b) // n
    for qa in (qa0 - 1, qa0, qa0 + 1, qa0 + 2):
        for qb in (qb0 - 1, qb0, qb0 + 1, qb0 + 2):
            xx = x - (qa * a - qb * b)
            yy = y - (qa * b + qb * a)
            if abs(xx) + abs(yy) <= k:
                return (xx, yy)
            
    raise AssertionError("no canonical representative")


class DenseGaussian:
    def __init__(self, k: int):
        if k < 1:
            raise ValueError("k must be >= 1")
        
        self.k = k
        self.coords: List[Coordinate] = [
            (x, y)
            for y in range(-k, k + 1)
            for x in range(-k, k + 1)
            if abs(x) + abs(y) <= k
        ]
        self.n = len(self.coords)
        self.index: Dict[Coordinate, int] = {c: i for i, c in enumerate(self.coords)}
        self.adj: List[List[int]] = [
            [self.index[canonical(k, x + dx, y + dy)] for dx, dy in DIRECTIONS]
            for x, y in self.coords
        ]
        self.rotation: List[int] = [self.index[(-y, x)] for x, y in self.coords]
        self.origin = self.index[(0, 0)]

    def node(self, c: Coordinate) -> int:
        return self.index[canonical(self.k, c[0], c[1])]


# ---------------------------------------------------------------------------
# Construction
# ---------------------------------------------------------------------------

def owner(k: int, x: int, y: int) -> int:
    if x == 0 and y == 0:
        return 0
    
    m = max(abs(x), abs(y))
    if (x >= 1 and y >= 0) or (x <= -1 and y <= 0):
        return 1 if (y == 0 or (m - k - 1) % 2 == 0) else 2
    
    return 1 if (x != 0 and (m - k) % 2 == 0) else 2


def leaf_direction(k: int, x: int, y: int) -> Coordinate:
    if y < 0:
        dx, dy = leaf_direction(k, -x, -y)
        return (-dx, -dy)
    
    if x == 0:
        return (1, 0) if (y - k) % 2 else (-1, 0)
    
    if abs(x) > y:
        return (1, 0)
    
    if y > abs(x):
        return (0, -1) if x > 0 else (0, 1)
    
    return (1, 0) if x > 0 else (0, 1)


def build_trees(net: DenseGaussian) -> Tuple[List[int], List[Set[Edge]]]:
    k = net.k
    own = [owner(k, x, y) for x, y in net.coords]
    T1: Set[Edge] = set()

    for u, (x, y) in enumerate(net.coords):
        if own[u] == 1:
            for w in net.adj[u]:
                if own[w] == 1 and u < w:
                    T1.add((u, w))
        elif own[u] == 2:
            dx, dy = leaf_direction(k, x, y)
            p = net.node((x + dx, y + dy))
            T1.add((min(u, p), max(u, p)))

    p = net.node((1, 0))
    T1.add((min(net.origin, p), max(net.origin, p)))
    R = net.rotation
    T2 = {(min(R[u], R[w]), max(R[u], R[w])) for u, w in T1}

    return own, [T1, T2]


# ---------------------------------------------------------------------------
# Certification and depth
# ---------------------------------------------------------------------------

def adjacency(n: int, edges: Set[Edge]) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n)]

    for u, w in edges:
        adj[u].append(w)
        adj[w].append(u)

    return adj


def bfs(adj: Sequence[Sequence[int]], src: int) -> List[int]:
    dist = [-1] * len(adj)
    dist[src] = 0
    dq = deque([src])

    while dq:
        u = dq.popleft()
        for w in adj[u]:
            if dist[w] < 0:
                dist[w] = dist[u] + 1
                dq.append(w)

    return dist


def certify(net: DenseGaussian, own: List[int], trees: List[Set[Edge]]) -> None:
    n = net.n
    graph_edges = {(min(u, w), max(u, w)) for u in range(n) for w in net.adj[u]}
    internal = []

    for j, T in enumerate(trees, start=1):
        if len(T) != n - 1 or not T <= graph_edges:
            raise RuntimeError(f"T{j} has the wrong edge set")
        adj = adjacency(n, T)
        if min(bfs(adj, 0)) < 0:
            raise RuntimeError(f"T{j} is not connected")
        inner = {v for v in range(n) if len(adj[v]) > 1}
        if inner != {v for v in range(n) if own[v] == j}:
            raise RuntimeError(f"internal nodes of T{j} differ from I{j}")
        internal.append(inner)

    if trees[0] & trees[1]:
        raise RuntimeError("trees share an edge")
    
    if internal[0] & internal[1]:
        raise RuntimeError("trees share an internal node")
    
    R = net.rotation
    if {(min(R[u], R[w]), max(R[u], R[w])) for u, w in trees[0]} != trees[1]:
        raise RuntimeError("T2 != R(T1)")


def center_depth_diameter(n: int, edges: Set[Edge]) -> Tuple[int, int, int]:
    adj = adjacency(n, edges)
    d0 = bfs(adj, 0)
    a = max(range(n), key=d0.__getitem__)
    da = bfs(adj, a)
    b = max(range(n), key=da.__getitem__)
    diameter = da[b]
    db = bfs(adj, b)

    centre = next(v for v in range(n)
                  if da[v] + db[v] == diameter and db[v] == (diameter + 1) // 2)
    
    return centre, (diameter + 1) // 2, diameter


def depth_formula(k: int) -> int:
    return -(-3 * k // 2) + 1 - (1 if k % 4 == 1 else 0)


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def construct(k: int) -> Tuple[DenseGaussian, List[int], List[Set[Edge]], List[Tuple[int, int, int]]]:
    net = DenseGaussian(k)
    own, trees = build_trees(net)
    certify(net, own, trees)
    stats = [center_depth_diameter(net.n, T) for T in trees]

    return net, own, trees, stats


def ascii_picture(net: DenseGaussian, own: List[int]) -> str:
    k = net.k
    rows = []

    for y in range(k, -k - 1, -1):
        row = []
        for x in range(-k, k + 1):
            if abs(x) + abs(y) > k:
                row.append(" ")
            else:
                row.append("o#."[own[net.index[(x, y)]]])
        rows.append("".join(row).rstrip())
        
    return "\n".join(rows)


def export_edges_csv(net: DenseGaussian, trees: List[Set[Edge]], stats, path: Path) -> None:
    with path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["tree", "parent", "child", "child_depth"])

        for j, (T, (root, _, _)) in enumerate(zip(trees, stats), start=1):
            adj = adjacency(net.n, T)
            dist = bfs(adj, root)

            for u, v in sorted(T):
                parent, child = (u, v) if dist[u] < dist[v] else (v, u)
                w.writerow([j, net.coords[parent], net.coords[child], dist[child]])


def fmt(c: Coordinate) -> str:
    x, y = c
    return f"{x}{'+' if y >= 0 else '-'}{abs(y)}i"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--k", type=int, help="construct and certify for this k")
    ap.add_argument("--range", type=int, nargs=2, metavar=("KMIN", "KMAX"), help="certify every k in [KMIN, KMAX] and check the depth formula")
    ap.add_argument("--picture", action="store_true", help="print the ownership map (# = I1, . = I2)")
    ap.add_argument("--edges-csv", type=Path, help="write both trees as parent/child CSV")
    args = ap.parse_args()

    if args.range:
        print(f"{'k':>4} {'n':>7} {'depth':>6} {'diam':>6} {'formula':>8}")
        for k in range(args.range[0], args.range[1] + 1):
            net, own, trees, stats = construct(k)
            (_, d1, D1), (_, d2, D2) = stats
            if not (d1 == d2 == depth_formula(k) and D1 == D2 == 2 * d1 - 1):
                raise RuntimeError(f"k={k}: depth {d1}/{d2}, formula {depth_formula(k)}")
            print(f"{k:>4} {net.n:>7} {d1:>6} {D1:>6} {'ok':>8}", flush=True)
        return

    if args.k is None:
        ap.error("give --k or --range")

    net, own, trees, stats = construct(args.k)
    print(f"G_{{{args.k}+{args.k + 1}i}}: n = {net.n}, |I1| = |I2| = {own.count(1)}")
    print("certified: spanning trees, edge-disjoint, inner-node-disjoint, T2 = R(T1)")

    for j, (root, depth, diameter) in enumerate(stats, start=1):
        print(f"T{j}: centre {fmt(net.coords[root])}, depth {depth}, diameter {diameter}")

    print(f"closed form: depth {depth_formula(args.k)}, diameter {2 * depth_formula(args.k) - 1}")

    if args.picture:
        print(ascii_picture(net, own))
        
    if args.edges_csv:
        export_edges_csv(net, trees, stats, args.edges_csv)
        print(f"edges written to {args.edges_csv}")