"""terms of the two-loop beta functions, sorted by the way they are contracted, and choice of the products that are computed only once"""
from reduction import *
import random
def ori(w):
    """word as slot matrix M[a,x] -> (string, transposed)"""
    if not w: return ('',0)
    return (''.join(L[l] for l in FLIP(w)),1) if w[0][-1]=='^' else (''.join(L[l] for l in w),0)
def flip(w): return (w[0],1-w[1]) if w[0] else w
def build(loop):
    W=load('warsaw'); ten={}; mats=defaultdict(dict); nums=defaultdict(dict)
    # ten[out,perm][in,conj][(w0..w3)] = poly ; mats[target][source,Lw,Rw]=poly, target=(out,None) or (out,(x0,x1,i,j),word); source: ('C',in,conj,tr) | ('K',in,conj,i,j,w,tr) ; or number source ('N',..), word
    ten=defaultdict(lambda:defaultdict(dict))
    for n in SM+WARSAW:
        ro=rank(n)
        for z,p in reduce(n,W[n][loop]):
            C,ee=z; D=defaultdict(dict)
            for (s,tr,i),c in p.items(): D[tuple(m for m,_ in s if A.isC(m))][(tuple(x for x in s if not A.isC(x[0])),tr,i)]=c
            ee=[(int(a[1])-1,int(b[1])-1,ori(w)) for a,b,w in ee]; ee=[(a,b,w) if a<b else (b,a,flip(w)) for a,b,w in ee]
            for m,poly in D.items():
                assert len(m)<=1 and not (m and C)
                if C:
                    c0,cj,sl=C; free=[(k,int(q[1][1])-1,ori(q[2])) for k,q in enumerate(sl) if q[0]=='e']; pr=[(k,q[1],ori(q[2])) for k,q in enumerate(sl) if q[0]=='s']
                    pr=[(a,b,w) if a<b else (b,a,flip(w)) for a,b,w in pr]
                    if len(free)==4: ten[n,tuple(f[1] for f in free)][c0,cj][tuple(f[2] for f in free)]=poly; continue
                    if len(free)==2:
                        s=('K',c0,cj)+pr[0] if pr else ('C',c0,cj); (k1,x1,w1),(k2,x2,w2)=free; tr=0
                        if x1>x2: x1,w1,x2,w2,tr=x2,w2,x1,w1,1
                        t=(n,None,None) if not ee else (n,(x1,x2)+ee[0][:2],ee[0][2]); key=(s+(tr,),w1,w2); assert key not in mats[t]; mats[t][key]=poly; continue
                    s=('N',c0,cj)+tuple(sorted(pr))
                else: s=('S',)+m      # one of the numbers C_i, or no coefficient
                if ro==0: nums[n][s]=poly
                elif ro==2: mats[n,None,None][s,ee[0][2]]=poly
                else: ee=sorted(ee); mats[n,ee[0][:2]+ee[1][:2],ee[1][2]][s,ee[0][2]]=poly
    return ten,mats,nums
def plan_legs(ten,axpy=.25,seed=0,rounds=30):
    """each term = product X of one coefficient with matrices (shared, computed once) + a last matrix, summed over its words. Returns {topology+term: slot of the last matrix or None}"""
    T=[(t,c,w) for t in ten for c in ten[t] for w in ten[t][c]]; rnd=random.Random(seed); nn=lambda w:tuple(k for k in range(4) if w[k][0])
    wo=lambda w,m:tuple(('',0) if k==m else w[k] for k in range(4)); fin=Counter(); node=Counter(); ch={}
    opts={x:[*nn(x[2]),None] if nn(x[2]) else [None] for x in T}
    def use(x,m): # (final operations, node)
        t,c,w=x; X=w if m is None else wo(w,m); return ((t,c,X,m),(c,X))
    def add(x,m,s): f,X=use(x,m); fin[f]+=s; node[X]+=s
    def cost(x,m):
        f,X=use(x,m); q=0 if fin[f] else (axpy if m is None else 1); k=len(nn(X[1]))
        if k and not node[X]: q+=1 if k==1 or any(node[(X[0],wo(X[1],j))] for j in nn(X[1])) else k
        return q
    for x in T: ch[x]=rnd.choice(opts[x]); add(x,ch[x],1)
    for r in range(rounds):
        rnd.shuffle(T); mv=0
        for x in T:
            add(x,ch[x],-1); b=min(opts[x],key=lambda m:(cost(x,m),rnd.random())); mv+=b!=ch[x]; ch[x]=b; add(x,b,1)
    nodes={X for X in node if node[X]>0 and nn(X[1])}; todo=sorted(nodes,key=lambda X:-len(nn(X[1])))
    par={}
    for k in (4,3,2):
        for X in sorted(x for x in nodes if len(nn(x[1]))==k):
            c=[(X[0],wo(X[1],j)) for j in nn(X[1])]; e=[y for y in c if y in nodes]; y=e[0] if e else c[0]
            nodes.add(y)
    f=[k for k in fin if fin[k]>0]; return ch,nodes,sum(1 for k in f if k[3] is not None),sum(1 for k in f if k[3] is None)
from collections import Counter
if __name__=='__main__':
    ten,mats,nums=build(2); print('tensor sums',len(ten),'matrix targets',len(mats),'numbers',len(nums))
    for s in range(6):
        ch,nodes,a,b=plan_legs(ten,seed=s); print('products kept',len(nodes),'last matrices',a,'plain sums',b,'total',len(nodes)+a)
    K=Counter(); N=set(); pr=0; ax=0; lw=0
    for t,d in mats.items():
        LR=set()
        for k in d:
            if len(k)==3: K[k[0]]+=1; LR.add(k[1:]); ax+=1
            else: N.add(k[0]); lw+=1
        Ls={l for l,r in LR if l[0]}; Rs={r for l,r in LR if r[0]}
        pr+=min(sum(1 for l,r in LR if r[0])+len(Ls),sum(1 for l,r in LR if l[0])+len(Rs))
    print('matrix sources',len(K),'of them traces',len({k[:-1] for k in K if k[0]=='K'}),'transposed',sum(k[-1] for k in K),'matrix products',pr,'terms in the matrix sums',ax,'numbers x word',lw,'different numbers',len(N))
    print('outer',sum(1 for t in mats if t[1]),'of them with 1:',sum(1 for t in mats if t[1] and not t[2][0]), 'polynomials',sum(len(d) for d in mats.values())+sum(len(c) for t in ten.values() for c in t.values())+sum(map(len,nums.values())))
    from itertools import chain
    P=Counter(len(p) for d in mats.values() for p in d.values()); print(sorted(P.items()))
