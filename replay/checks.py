#!/usr/bin/env python3
"""Deterministic rational checks for How much faster can independent walks cover a graph?
All Markov, linear algebra and path calculations use fractions.Fraction.
The finite tests do not establish the universal constants in the paper.
"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from collections import Counter
import csv
from math import prod

counts = Counter()
def check(name, expr):
    assert expr, name
    counts[name] += 1

def mat(n, entry):
    return [[F(entry(i,j)) for j in range(n)] for i in range(n)]

def diag(d):
    return mat(len(d), lambda i,j: d[i] if i==j else 0)

def mv(A,x):
    return [sum(a*b for a,b in zip(row,x)) for row in A]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mm(A,B):
    columns = list(zip(*B))
    return [[dot(row,col) for col in columns] for row in A]

def sub(A,S):
    return [[A[i][j] for j in S] for i in S]

def inv(A):
    n = len(A)
    W = [list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        pos = next(p for p in range(i,n) if W[p][i])
        W[i],W[pos] = W[pos],W[i]
        W[i] = [a/W[i][i] for a in W[i]]
        for j in range(n):
            if j != i:
                fac = W[j][i]
                W[j] = [x-fac*y for x,y in zip(W[j], W[i])]
    return [row[n:] for row in W]

def psd(A):
    # Check all principal minors through a rational Schur complement.
    while A:
        assert all(A[i][j]==A[j][i] for i in range(len(A)) for j in range(len(A)))
        if A[0][0]<0: return False
        if A[0][0]==0:
            if any(A[0]): return False
            A = [row[1:] for row in A[1:]]
        else:
            A = [[A[i][j]-A[i][0]*A[0][j]/A[0][0] for j in range(1,len(A))]
                 for i in range(1,len(A))]
    return True

def Iminus(A,r=F(1)):
    return mat(len(A), lambda i,j: (i==j)-r*A[i][j])

def chain(C):
    degrees = list(map(sum,C))
    pi = [F(a,sum(degrees)) for a in degrees]
    P = mat(len(C),lambda i,j:F(C[i][j],degrees[i]))
    return P,pi

def hit(P,y):
    # Direct solution with absorbing target.
    S = [i for i in range(len(P)) if i!=y]
    H = inv(sub(Iminus(P),S))
    return [sum(H[S.index(i)]) if i!=y else F(0) for i in range(len(P))]

def cover(P):
    # Inclusion-exclusion for E_x C_1 from all starts.
    n=len(P)
    res=[F(0)]*n
    for l in range(1,n):
        for S in combinations(range(n),l):
            H=inv(sub(Iminus(P),S))
            for a,x in enumerate(S):
                res[x]+=(-1)**(n-l+1)*sum(H[a])
    return max(res)

def probs(P,pi,max_m,K):
    # Signed sums of exact avoidance probabilities, times 0 through m-1.
    n=len(P)
    r={(m,k):[F(0)]*(n+1) for m in range(1,max_m+1) for k in K}
    for l in range(1,n):
        for S in combinations(range(n),l):
            B=sub(P,S)
            v=[F(1)]*l
            for m in range(1,max_m+1):
                avg=dot([pi[i] for i in S],v)
                for k in K:
                    sign=(-1)**(n-l+1)
                    r[m,k][-1]+=sign*avg**k
                    for a,x in enumerate(S):
                        r[m,k][x]+=sign*v[a]**k
                v=mv(B,v)
    for (m,k),v in r.items():
        check("probabilities in [0,1]",all(0<=a<=1 for a in v))
        if m>1: check("horizon monotonicity",all(a<=b for a,b in zip(v,r[m-1,k])))
        if k>1: check("count monotonicity",all(a<=b for a,b in zip(v,r[m,k-1])))
    return r

def exact_two_walks(P,pi,m):
    # Independent check by explicit pairs of paths represented by visit masks.
    states=Counter({(x,1<<x):p for x,p in enumerate(pi)})
    for _ in range(m-1):
        fresh=Counter()
        for (x,S),p in states.items():
            for y,q in enumerate(P[x]):
                if q: fresh[y,S|(1<<y)]+=p*q
        states=fresh
    masks=Counter()
    for (x,S),p in states.items(): masks[S]+=p
    return sum((p*q for S,p in masks.items() for T,q in masks.items()
                if (S|T)!=(1<<len(P))-1),F(0))

def resolvent(P,pi,T,pr):
    n=len(P)
    I=range(n)
    lam=F(1,T)
    L=mm(diag(pi),Iminus(P))
    G=inv(mat(n,lambda i,j:L[i][j]+(lam*pi[i] if i==j else 0)))
    g=mat(n,lambda x,i:lam*G[i][x])
    check("resolvent mass",all(dot(pi,col)==1 for col in zip(*g)))
    check("resolvent symmetry",g==list(map(list,zip(*g))))
    check("resolvent energy",psd(mat(n,lambda i,j:
        L[i][j]-lam*((pi[i] if i==j else 0)-pi[i]*pi[j]*g[i][j]))))
    k=[1+((2*x+T)%4) for x in I]
    p=[1-pr[T+1,k[x]][x] for x in I]
    q=sum(pi[x]*p[x]/k[x] for x in I)
    if q==0:
        counts["zero-probability choices"]+=1
        return q
    sigma=[pi[x]*p[x]/(k[x]*q) for x in I]
    check("start distribution",sum(sigma)==1)
    extra=mat(n,lambda i,j:0)
    # Use a small threshold to force some exceptional sets in small tests.
    bad=[F(0)]*n
    for x in I:
        if not sigma[x]: continue
        a=pi[x]/sigma[x]
        check("common comparison scale",F(k[x],1)/(a*p[x])==1/q)
        v=[lam*min(1,a*g[x][i]) for i in I]
        B=mat(n,lambda i,j:L[i][j]+(pi[i]*v[i] if i==j else 0))
        Bi=inv(B)
        h=[1+a*lam*Bi[i][x] for i in I]
        s=mv(B,h)
        check("source",all(s[i]==pi[i]*v[i]+(a*lam if i==x else 0) for i in I))
        check("h bounds",all(1<=h[i]<=2+a*g[x][i] for i in I))
        C=mat(n,lambda i,j:pi[i]*P[i][j]*h[i]*h[j])
        root=[h[i]*s[i] for i in I]
        degree=[sum(C[i])+root[i] for i in I]
        check("augmented degrees",all(degree[i]==pi[i]*h[i]**2*(1+v[i]) for i in I))
        grounded=mat(n,lambda i,j:(degree[i] if i==j else 0)-C[i][j])
        check("grounded precision",grounded==mm(mm(diag(h),B),diag(h)))
        phi=mm(mm(diag(h),inv(grounded)),diag(h))
        rest=[i for i in I if i!=x]
        conditioned=mat(n,lambda i,j:phi[i][j]-phi[i][x]*phi[x][j]/phi[x][x])
        check("conditioned covariance",sub(conditioned,rest)==inv(sub(B,rest)))
        # Sum over all possible suffixes in the augmented network. The last
        # edge to o uses only the Dv part. Verify the resulting survival
        # transform, then check every admitted prefix through time T.
        R=mat(n,lambda i,j:C[i][j]/degree[i])
        back=[root[i]/degree[i]*pi[i]*v[i]/s[i] for i in I]
        end=mv(inv(Iminus(R)),back)
        check("all suffixes to selected return",all(end[i]*h[i]==1 for i in I))
        layer=[(x,root[x]*a*lam/s[x],F(1),F(1))]
        for t in range(T+1):
            nxt=[]
            for i,mass,plain,adjust in layer:
                check("individual thinned prefix",
                      mass*end[i]*adjust==a*lam*plain/(1+lam)**t)
                if t<T:
                    for j in I:
                        if P[i][j]:
                            nxt.append((j,mass*R[i][j],plain*P[i][j],
                                        adjust*(1+v[i])/(1+lam)))
            layer=nxt
        for i in I:
            if a*g[x][i]>2: bad[i]+=sigma[x]
            val=sigma[x]*pi[i]*v[i]
            extra[x][x]+=val
            extra[i][i]+=val
            extra[x][i]-=val
            extra[i][x]-=val
    check("averaged energy order",psd(mat(n,lambda i,j:2*L[i][j]-extra[i][j])))
    check("exceptional mass at R=2",max(bad)<=F(1,2))
    if max(bad): counts["nonempty exceptional sets"]+=1
    return q

def transforms(P,pi):
    n=len(P)
    lazy=mat(n,lambda i,j:((i==j)+P[i][j])/2)
    I=range(n)
    rho=max(hit(lazy,j)[i]+hit(lazy,i)[j] for i,j in combinations(I,2))
    check("lazy commute range",n<=rho<=4*cover(P))
    for lam in [F(1,13), F(1), F(7,3)]:
        invL=inv(mat(n,lambda i,j:((1+lam) if i==j else 0)-lazy[i][j]))
        for y in I:
            f=[invL[i][y]/invL[y][y] for i in I]
            a=mv(lazy,f)
            check("hitting transform",f[y]==1 and min(f)>0 and max(f)==1 and
                  all(a[i]==(1+lam)*f[i] for i in I if i!=y))
            edge=sum(pi[i]*lazy[i][j]*(f[i]-f[j])**2/(f[i]*f[j]) for i,j in combinations(I,2))
            check("log-energy edge identity",edge==sum(pi[i]*(a[i]-f[i])/f[i] for i in I)<=lam)
    base=max(dot(pi,hit(P,j)) for j in I)
    for m in [1,2,5,13,64]:
        th=1-F(1,m)
        Q=mat(n,lambda i,j:th*P[i][j]+pi[j]/m)
        G=mm(inv(Iminus(P,th)),diag([1/p for p in pi]))
        b=max(dot(pi,hit(Q,j)) for j in I)
        check("reset hitting bounds",base/(1+base/m)<=b<=2*base)
        check("reset diagonal",all(G[j][j]==m+dot(pi,hit(Q,j)) for j in I))
        check("reset Poisson equation",all(hit(Q,j)==[G[j][j]-G[i][j] for i in I] for j in I))
        d=[F(i+1,i+5) if i%3 else F(0) for i in I]
        v=mv(inv(mat(n,lambda i,j:(i==j)+G[i][j]*d[j])),[1]*n)
        check("single path Laplace recursion",
              all((1+d[i]/pi[i])*v[i]==F(1,m)+th*mv(P,v)[i] for i in I))
        check("Poisson shift factor",1-dot(pi,v)==m*dot(d,v))
        for y in I:
            S=[i for i in I if i!=y]
            miss=dot([pi[i] for i in S],mv(inv(Iminus(sub(P,S),th)),[F(1,m)]*len(S)))
            check("geometric first visit",1-miss==m/G[y][y])
    return rho

def family():
    for n in range(2,5):
        edges=list(combinations(range(n),2))
        for mask in range(1<<len(edges)):
            E=[e for i,e in enumerate(edges) if (mask>>i)&1]
            S={0}
            for _ in range(n):
                for i,j in E:
                    if i in S or j in S: S.update((i,j))
            if len(S)!=n: continue
            for pattern in ['simple','weighted']:
                W=mat(n,lambda i,j:0)
                for i,j in E:
                    W[i][j]=W[j][i]=F(1 if pattern=='simple' else 1+(7*i+11*j+mask)%17)
                if pattern=='weighted':
                    for i in range(n): W[i][i]=F((i+mask)%4)
                yield f'{pattern}_{n}_{mask}', W
    yield "iid_uniform_two",[[1,1],[1,1]]
    yield "almost_absorbing",[[100000,1],[1,99]]
    yield "unequal_bottleneck",[[50,80,0,0,0],[80,0,1,0,0],[0,1,0,750,0],
                                 [0,0,750,3,200],[0,0,0,200,0]]
    yield "five_spokes_and_holds", [[200,1,5,11,101,2],[1,0,0,0,0,0],[5,0,0,0,0,0],
                                   [11,0,0,19,0,0],[101,0,0,0,0,0],[2,0,0,0,0,0]]
    yield "six_cycle",mat(6,lambda i,j:int((i-j)%6 in [1,5]))

def main():
    rows=[]
    for name,C in family():
        P,pi=chain(C)
        t=cover(P)
        pr=probs(P,pi,7,range(1,5))
        for m in range(1,8):
            check("two independent paths via masks",exact_two_walks(P,pi,m)==pr[m,2][-1])
            if len(pi)==2:
                for k in range(1,5):
                    check("two states",pr[m,k][-1]==sum(pi[i]**k*P[i][i]**(k*(m-1)) for i in [0,1]))
        rho=transforms(P,pi)
        for T in (1,2,4,6):
            q=resolvent(P,pi,T,pr)
            rows.append([name,len(pi),T,t,rho,q,t*q/T,pr[T+1,2][-1],dot(pi,pr[T+1,2][:-1])])
        if name=="iid_uniform_two":
            check("counterexample reset law",t==2 and all(row==pi for row in P))
            for m in [1,2,4,100,10**6]:
                Q=mat(2,lambda i,j:(1-F(1,m))*P[i][j]+pi[j]/m)
                check("counterexample F_m=2",cover(Q)==2)
            for k in range(1,10):
                u=sum(pi[i]**k/(1-P[i][i]**k) for i in [0,1])
                check("stationary mean, iid uniform two",u==F(2,2**k-1))
    with Path('cases.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(["case","n","T","t_star","rho_lazy","q","t_star_q_over_T",
                      "independent_two_fail_at_T","shared_two_fail_at_T"])
        out.writerows(rows)
    print("Exact rational checks completed")
    print("networks",len(rows)//4)
    print("network/horizon pairs",len(rows))
    for item in sorted(counts): print(item,counts[item])
    print("PASS")
if __name__=="__main__":
    main()
