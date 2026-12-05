"""
Independent, dependency-free model of the staircase construction for the
dense Gaussian network G_k = G_{k+(k+1)i}.
Coordinates are canonical representatives (x, y) with |x| + |y| <= k.
"""

from __future__ import annotations
from typing import Dict, Iterable, List, Set, Tuple

Coord = Tuple[int, int]
DIRS: Tuple[Coord, ...] = ((1, 0), (0, 1), (-1, 0), (0, -1))


# ---------------------------------------------------------------------------
# Network
# ---------------------------------------------------------------------------

def alpha(k: int) -> Coord:
    return (k, k + 1)


def canon(k: int, x: int, y: int) -> Coord:
    """Canonical representative of x+yi modulo alpha = k+(k+1)i."""
    a, b = k, k + 1
    n = a * a + b * b
    re = x * a + y * b
    im = y * a - x * b
    qa0 = re // n
    qb0 = im // n

    for qa in (qa0 - 1, qa0, qa0 + 1, qa0 + 2):
        for qb in (qb0 - 1, qb0, qb0 + 1, qb0 + 2):
            # subtract (qa + qb i)(a + b i) = (qa a - qb b) + (qa b + qb a) i
            xx = x - (qa * a - qb * b)
            yy = y - (qa * b + qb * a)
            if abs(xx) + abs(yy) <= k:
                return (xx, yy)
            
    raise AssertionError("no canonical representative found")


def nodes(k: int) -> List[Coord]:
    return [(x, y) for y in range(-k, k + 1) for x in range(-k, k + 1) if abs(x) + abs(y) <= k]


def neighbours(k: int, v: Coord) -> List[Coord]:
    x, y = v
    return [canon(k, x + dx, y + dy) for dx, dy in DIRS]


def rot(v: Coord) -> Coord:
    x, y = v
    return (-y, x)


def orbit(v: Coord) -> List[Coord]:
    out = [v]

    for _ in range(3):
        out.append(rot(out[-1]))

    return out


# ---------------------------------------------------------------------------
# Ownership
# ---------------------------------------------------------------------------

def in_regular(v: Coord) -> bool:
    x, y = v

    if v == (0, 0):
        return False
    
    ax, ay = abs(x), abs(y)
    h = ax > ay or (ax == ay and x * y > 0)

    return h != (max(ax, ay) % 2 == 1)


def ell(k: int) -> int:
    return (k - 1) // 3


def staircase_seeds(k: int) -> List[Coord]:
    return [(2 * m + 3, m) for m in range(ell(k))]


SMALL_BRANCH: Dict[int, List[Coord]] = {1: [], 2: [], 3: [(3, 0)], 4: [], 5: [], 6: [], 7: [], 8: [], 9: [(8, 0)], 10: [], 11: [(9, 0)], 12: [(10, -1)], 13: [(11, 0)], 14: [(11, 0)], 15: [(11, 2), (13, 0)], 16: [(14, 0)], 17: [(13, 3)], 18: [(13, 3), (15, 0)] }


def branch_seeds(k: int) -> List[Coord]:
    if k in SMALL_BRANCH:
        return list(SMALL_BRANCH[k])
    
    q, r = divmod(k, 3)

    if r == 0:
        return [(2 * q + 1, q - 3), (2 * q + 3, q - 4)]
    if r == 1:
        return [(2 * q + 4, 0), (2 * q + 6, -1)]
    
    return [(2 * q + 3, q - 2), (2 * q + 6, 0)]


def toggle_orbits(S: Set[Coord], seeds: Iterable[Coord]) -> Set[Coord]:
    S = set(S)

    for s in seeds:
        S ^= set(orbit(s))

    return S


def ownership(k: int) -> Tuple[Set[Coord], Set[Coord], Set[Coord]]:
    Ireg = {v for v in nodes(k) if in_regular(v)}
    IS = toggle_orbits(Ireg, staircase_seeds(k))
    I1 = toggle_orbits(IS, branch_seeds(k))
    return Ireg, IS, I1


# ---------------------------------------------------------------------------
# Forced edges
# ---------------------------------------------------------------------------

def initial_staircase(k: int, x0: int = 2, y0: int = 0) -> List[Tuple[Coord, Coord]]:
    res = []
    m = 0
    inside = lambda c: abs(c[0]) + abs(c[1]) <= k

    while True:
        a = (x0 + 2 * m, y0 + m)
        b = (x0 + 2 * m + 1, y0 + m)
        c = (x0 + 2 * m + 2, y0 + m)

        if not (inside(a) and inside(b) and inside(c)):
            break

        res += [(a, b), (b, c)]
        na = (x0 + 2 * (m + 1), y0 + m + 1)
        nb = (x0 + 2 * (m + 1) + 1, y0 + m + 1)
        nc = (x0 + 2 * (m + 1) + 2, y0 + m + 1)

        if inside(na) and inside(nb) and inside(nc):
            res.append((c, (c[0], c[1] + 1)))

        m += 1

    return res


class _DSU:
    def __init__(self):
        self.p: Dict[Coord, Coord] = {}

    def find(self, a):
        self.p.setdefault(a, a)

        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]

        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def wrapped_scan(k: int, IS: Set[Coord], stair, x0: int = 2, y0: int = 0, cycles: int = 2):
    edges = [tuple(e) for e in stair]

    if k <= 1:
        return edges, []
    
    eset = {frozenset(e) for e in edges}
    dsu = _DSU()

    for a, b in edges:
        dsu.union(a, b)

    period = max(1, k - 1)
    start = sum(1 for a, b in edges if a[1] == b[1]) // 2
    accepted = []

    for m in range(start, cycles * period):
        ym = y0 + (m % period)
        ua = canon(k, x0 + 2 * m, ym)
        ub = canon(k, x0 + 2 * m + 1, ym)
        uc = canon(k, x0 + 2 * m + 2, ym)

        if len({ua, ub, uc}) != 3:
            continue
        if not all(v in IS for v in (ua, ub, uc)):
            continue
        if ub not in neighbours(k, ua) or uc not in neighbours(k, ub):
            continue

        new = [e for e in ((ua, ub), (ub, uc)) if frozenset(e) not in eset]
        ok = True

        if len(new) == 2:
            if dsu.find(ua) == dsu.find(ub):
                ok = False
            elif dsu.find(uc) in (dsu.find(ua), dsu.find(ub)):
                ok = False
        elif len(new) == 1:
            a, b = new[0]
            if dsu.find(a) == dsu.find(b):
                ok = False
        if not ok:
            continue

        for a, b in new:
            dsu.union(a, b)
            eset.add(frozenset((a, b)))
            edges.append((a, b))

        if new:
            accepted.append((m, (ua, ub, uc)))

    return edges, accepted
