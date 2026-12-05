# Fidelity check: exact mean default-path length of Tapolcai protection routing on
# the Pai et al. dual-CIST, to compare with Avg_0 in Table IV of their paper.
# Expected (theirs, 4M samples): 4.83 7.38 10.83 14.70 19.50 24.71 30.84 37.39 44.85 52.73

import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pai_cist import construct_pai
from lring_cist import adjacency, bfs

for k in range(3,13):
    net,trees,_=construct_pai(k); n=net.n
    A=[adjacency(n,T) for T in trees]
    deg=[[len(a[v]) for v in range(n)] for a in A]
    tot=0;cnt=0

    for d in range(n):
        # orientation: tree index 'b' in which d is a leaf (L1 role)
        b = 1 if deg[1][d]==1 else 0; a=1-b
        L={a: {v for v in range(n) if deg[a][v]==1 and deg[b][v]!=1}, b:{v for v in range(n) if deg[b][v]==1}}
        adj=[[] for _ in range(n)]
        for t in (a,b):
            for u in range(n):
                if u in L[t]: continue
                for w in A[t][u]:
                    if w not in L[t]: adj[u].append(w)
        e=A[b][d][0]; adj[d].append(e); adj[e].append(d)
        dist=bfs(adj,d); assert min(dist)>=0
        tot+=sum(dist); cnt+=n-1

    print(k, round(tot/cnt,2))
