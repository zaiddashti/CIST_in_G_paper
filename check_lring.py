"""
Lemma-by-lemma check of the L-ring construction of the manuscript (Sections IV and V).
The proofs there are by hand; this script checks every individual statement for a range of k.
Usage: python check_lring.py KMIN KMAX
"""

from __future__ import annotations
import sys
from collections import deque
from model import canon, nodes, neighbours, rot

def neg(v):
    return (-v[0], -v[1])


def in_D(v):
    return v[0] >= 1 and v[1] >= 0


def own_D(k, v):
    x, y = v
    return 1 if (y == 0 or (max(x, y) - k - 1) % 2 == 0) else 2


def own(k, v):
    if v == (0, 0):
        return 0
    
    q, t = v, 0

    while not in_D(q):
        q, t = rot(rot(rot(q))), t + 1        
    
    o = own_D(k, q)

    return o if t % 2 == 0 else 3 - o


def leaf_dir(k, v):
    x, y = v

    if y < 0:
        d = leaf_dir(k, neg(v))
        return neg(d)
    
    if x == 0:
        return (1, 0) if (y - k) % 2 else (-1, 0)
    
    if abs(x) > y:
        return (1, 0)
    
    if y > abs(x):
        return (0, -1) if x > 0 else (0, 1)
    
    return (1, 0) if x > 0 else (0, 1)


def predicted_edges(k):
    P = lambda m: (m - k - 1) % 2 == 0
    b = lambda x: (x, k - x)
    E = set()

    def addsym(p, q):
        E.add(frozenset((p, q)))
        E.add(frozenset((neg(p), neg(q))))

    for x in range(1, k):
        addsym((x, 0), (x + 1, 0))

    for m in range(1, k):
        f = (lambda p: p) if P(m) else rot
        col = [(m, y) for y in range(1, min(m, k - m) + 1)]
        row = [(x, m) for x in range(min(m - 1, k - m), 0, -1)]
        paths = [col + row] if 2 * m <= k else [col, row]
        for pth in paths:
            for p, q in zip(pth, pth[1:]):
                addsym(f(p), f(q))
        if P(m):
            addsym((m, 1), (m, 0))                     
        else:
            addsym(neg(rot((1, m))), (m, 0))          
        if 2 * m > k:
            addsym(f(b(m)), f(neg(b(k - m))))    

    m0 = (k + 1) // 2
    c = b(k // 2) if k % 2 == 0 else b((k - 1) // 2)
    f = (lambda p: p) if P(m0) else rot
    E.add(frozenset((f(c), f(neg(c)))))    

    return E


def bfs(adj, s):
    dist = {s: 0}
    dq = deque([s])

    while dq:
        u = dq.popleft()
        for w in adj[u]:
            if w not in dist:
                dist[w] = dist[u] + 1
                dq.append(w)

    return dist


def check(k):
    V = nodes(k)
    O = {v: own(k, v) for v in V}
    J1 = [v for v in V if O[v] == 1]
    J2 = [v for v in V if O[v] == 2]

    assert all(O[rot(v)] == 3 - O[v] for v in V if v != (0, 0))
    assert len(J1) == len(J2) == k * (k + 1)

    b = lambda x: (x, k - x)
    for x in range(k + 1):
        assert canon(k, x, k - x + 1) == neg(b(k - x)), "W north"
    for x in range(k):
        assert canon(k, x + 1, k - x) == neg(b(k - 1 - x)), "W east"
    assert canon(k, k + 1, 0) == (0, k), "W special"

    S1 = set(J1)
    actual = {frozenset((u, w)) for u in J1 for w in neighbours(k, u) if w in S1}
    assert actual == predicted_edges(k), "E"
    adj1 = {u: [w for w in neighbours(k, u) if w in S1] for u in J1}
    assert len(actual) == len(J1) - 1 and len(bfs(adj1, J1[0])) == len(J1), "T"
    # (L)
    par = {}
    for v in J2:
        d = leaf_dir(k, v)
        u = canon(k, v[0] + d[0], v[1] + d[1])
        assert O[u] == 1, ("L target", v)
        par[v] = u
    E1 = {frozenset((v, u)) for v, u in par.items()}
    RE1 = {frozenset((rot(v), rot(u))) for v, u in par.items()}
    assert not (E1 & RE1), "L conflict"

    T1 = set(actual) | E1 | {frozenset(((0, 0), (1, 0)))}
    T2 = {frozenset(rot(v) for v in e) for e in T1}
    G = {frozenset((u, w)) for u in V for w in neighbours(k, u)}
    n = len(V)
    for T in (T1, T2):
        assert len(T) == n - 1 and T <= G, "C size"
    assert not (T1 & T2), "C disjoint"
    adjT = {v: [] for v in V}
    for e in T1:
        p, q = tuple(e)
        adjT[p].append(q)
        adjT[q].append(p)
    assert len(bfs(adjT, (0, 0))) == n, "C spanning"
    inner1 = {v for v in V if len(adjT[v]) > 1}
    assert inner1 == S1, "C internal"

    m0 = (k + 1) // 2
    X = {(j, 0) for j in range(1, k + 1)}
    for j in range(1, k):
        if j == m0:
            continue
        dist = bfs({v: [w for w in adjT[v] if w not in X or w == (j, 0)]
                    for v in V}, (j, 0))
        ell = max(dist.values())
        want = 2 * j if j < m0 else 2 * (k - j) + 1
        assert ell == want, ("H ell", j, ell, want)

    s = next(iter(V))
    d0 = bfs(adjT, s)
    a = max(d0, key=d0.get)
    da = bfs(adjT, a)
    D = max(da.values())
    d = (D + 1) // 2
    want = -(-3 * k // 2) + 1 - (1 if k % 4 == 1 else 0)
    assert d == want and D == 2 * d - 1, ("D", d, D, want)
    return d, D

if __name__ == "__main__":
    kmin, kmax = int(sys.argv[1]), int(sys.argv[2])
    bad = []
    for k in range(max(kmin, 2), kmax + 1):
        try:
            d, D = check(k)
            print(f"k={k:3d} ok depth={d} diameter={D}", flush=True)
        except AssertionError as e:
            print(f"k={k:3d} FAILED {e}", flush=True)
            bad.append(k)
    print("problems:", bad)