#!/usr/bin/env python3
"""Exhaustive exact checks for graph estimates. No external packages."""
from itertools import permutations, combinations
from fractions import Fraction as F
import csv
from checks import mat, diag, chain, inv, Iminus, mm, mv, dot, hit, cover, check, counts

def connected_types(n):
    edges=list(combinations(range(n),2))
    index={pair:i for i,pair in enumerate(edges)}
    seen=set()
    for mask in range(1,1<<len(edges)):
        if mask in seen: continue
        E=[e for i,e in enumerate(edges) if (mask>>i)&1]
        for perm in permutations(range(n)):
            p=sum(1<<index[tuple(sorted((perm[i],perm[j])))] for i,j in E)
            seen.add(p)
        S={0}
        for _ in range(n):
            for i,j in E:
                if i in S or j in S: S.update((i,j))
        if len(S)!=n: continue
        yield mask,E

def tree_data(n,E):
    A=mat(n,lambda i,j:int((min(i,j),max(i,j)) in E))
    P,pi=chain(A)
    W=2*len(E)
    d=min(map(sum,A))
    N=W/d
    H=[hit(P,i) for i in range(n)]
    R=sorted(((H[i][j]+H[j][i])/W,i,j) for i,j in E)
    check("Foster",sum(a for a,_,_ in R)==n-1)
    check("edge resistance",all(0<a<=1 for a,_,_ in R))
    parts=list(range(n))
    weight=F(0)
    integral=F(0)
    old=F(0)
    for r in sorted(set(a for a,_,_ in R)):
        c=len(set(parts))
        integral+=(r-old)*(c-1)
        for a,x,y in R:
            if a==r and parts[x]!=parts[y]:
                i,j=parts[x],parts[y]
                weight+=r
                parts=[i if v==j else v for v in parts]
        old=r
        check("component bound",len(set(parts))*d<=2*n+4*sum(a>r for a,_,_ in R))
    check("tree integral",weight==integral)
    check("tree length",W*weight<=6*n*N)
    leaves=sum(sum(row)==1 for row in A)
    if n>=3:
        if leaves:
            s=leaves
            check("leaf volume",W<=(n-s)*(n-s-1)+2*s)
        check("minimum stationary mass",N<=(n-1)*(n-2)+2)
    return P,pi,W*weight

def graph_checks():
    rows=[]
    for n,expected in [(2,1),(3,2),(4,6),(5,21)]:
        ntypes=0
        for mask,E in connected_types(n):
            ntypes+=1
            base,pi,w=tree_data(n,E)
            N=1/min(pi)
            for lazy in [0,1]:
                P=mat(n,lambda i,j:(base[i][j]+lazy*(i==j))/(1+lazy))
                check("second observation",all(
                   sum(pi[i]*(1-P[i][y]) for i in range(n) if i!=y)==1-(2-P[y][y])*pi[y]
                   for y in range(n)))
                for t in range(1,n+1):
                    m=t*t
                    th=1-F(1,m)
                    G=mm(inv(Iminus(P,th)),diag([1/p for p in pi]))
                    Q=mat(n,lambda i,j:th*P[i][j]+pi[j]/m)
                    Gmax=max(G[i][i] for i in range(n))
                    Fm=cover(Q)
                    check("diagonal estimate with slack",Gmax<=64*N*t)
                    check("mean-hit vs cover",Gmax-m<=Fm)
                    for y in range(n):
                        v=[F(i!=y) for i in range(n)]
                        for _ in range(m-1):
                            v=mv(P,v)
                            v[y]=F(0)
                        Hy=1-dot(pi,v)
                        check("fixed vs geometric hits",F(1,3)*m<=Hy*G[y][y]<=3*m)
                    rows.append((n,mask,lazy,m,N,w*(1+lazy),Gmax,Gmax/(N*t),Fm))
        check("nonisomorphic graph count",ntypes==expected)
    with open('graph_cases.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['n','edge_mask','half_lazy','m','N','tree_commute_length','G_max',
                         'G_max_over_N_sqrt_m','F_m'])
        writer.writerows(rows)
    print("Graph types",30)
    print("Walks and horizons",len(rows))
    for key in sorted(counts): print(key,counts[key])
    print("PASS")
if __name__=="__main__":
    graph_checks()
