"""choice of the products of matrices and coefficients that are computed once and used in several places (simulated annealing)"""
from terms import *
import math
from itertools import permutations
nn=lambda w:tuple(k for k in range(4) if w[k][0])
def wo(w,m): return tuple(('',0) if k in m else w[k] for k in range(4))
def options(x):
    """list of (operations that exist once per key, node used, number of sums)"""
    t,c,w=x; o=[]; S=nn(w)
    for k in range(len(S)+1):
        for pre in permutations(S,k):
            a=(t,); ops=[]
            for m in pre: ops.append(('X',a,m,w[m])); a=a+((m,w[m]),)
            X=wo(w,pre)
            o.append((tuple(ops)+(('P',a,c,X),),(c,X),k+0))
            for m in nn(X): o.append((tuple(ops)+(('W',a,c,wo(X,(m,)),m),),(c,wo(X,(m,))),k))
    return o
def plan(ten,seed=0,rounds=80,AX=.22,T0=.6):
    T=sorted((t,c,w) for t in ten for c in ten[t] for w in ten[t][c]); rnd=random.Random(seed); fin=Counter(); node=Counter(); ch={}
    opts={x:options(x) for x in T}
    # number of terms below an operation: its first use costs a matrix product (and the sum of its result into the level above is free: accumulation)
    def add(x,o,s):
        for f in o[0]: fin[f]+=s
        node[o[1]]+=s
    def cost(o):
        q=0
        for f in o[0]:
            if not fin[f]: q+=AX if f[0]=='P' else 1
        X=o[1]; k=len(nn(X[1]))
        if k and not node[X]: q+=1 if k==1 or any(node[(X[0],wo(X[1],(j,)))] for j in nn(X[1])) else k
        return q
    for x in T: ch[x]=rnd.choice(opts[x]); add(x,ch[x],1)
    for r in range(rounds):
        rnd.shuffle(T); Te=T0*(1-r/(rounds-10)) if r<rounds-10 else 0
        for x in T:
            add(x,ch[x],-1); cs=[(cost(o),o) for o in opts[x]]; mn=min(q for q,_ in cs)
            if Te>0: b=rnd.choices(cs,[math.exp(-(q-mn)/Te) for q,_ in cs])[0][1]
            else: b=rnd.choice([o for q,o in cs if q<mn+1e-9])
            ch[x]=b; add(x,b,1)
    nodes={X for X in node if node[X]>0 and nn(X[1])}
    for k in (4,3,2):
        for X in sorted(x for x in nodes if len(nn(x[1]))==k):
            c=[(X[0],wo(X[1],(j,))) for j in nn(X[1])]; e=[y for y in c if y in nodes]; nodes.add(e[0] if e else c[0])
    legs=len(nodes)+sum(1 for f in fin if fin[f]>0 and f[0]!='P'); ax=sum(1 for f in fin if fin[f]>0 and f[0]=='P'); return legs+AX*ax,legs,ax,len(nodes),ch,nodes
if __name__=='__main__':
    ten,mats,nums=build(2); tt={k:{a:dict(b) for a,b in v.items()} for k,v in ten.items()}
    from multiprocessing import Pool
    jobs=[(tt,s,r,.22,t) for t,r in ((.3,80),(.6,80),(.6,300),(1.,300)) for s in range(3)]
    with Pool(12) as p: R=p.starmap(plan,jobs)
    for j,r in zip(jobs,R): print('T0',j[4],'rounds',j[2],'seed',j[1],'cost %.0f, matrix products on tensors %d (kept %d), plain sums %d'%(r[0],r[1],r[3],r[2]))
