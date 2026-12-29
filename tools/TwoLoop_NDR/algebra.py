"""Exact algebra for beta functions, linear in the dimension-6 coefficients.
polynomial = list of terms (coef, scal, tens):  coef = Fraction;  scal = {name: power} (couplings, real coefficients, 'I');
tens = tuple of (name, conj, indices).  External indices are 'd1'..'d4'."""
from fractions import Fraction as Fr
from itertools import count
YUK=('Yu','Yd','Ye')
HERM2=set(); HERM4=set(); SYM4=set(); FIERZ=set()        # symmetry classes of the tensor coefficients, filled by names.py
_n=count()
def new(): return 'x%d'%next(_n)
def isC(n): return n[0]=='c' or n[0]=='C'
def order(t): return sum(p for n,p in t[1].items() if isC(n))+sum(isC(n) for n,_,_ in t[2])
def mul(a,b):
    out=[]
    for c1,s1,t1 in a:
        for c2,s2,t2 in b:
            s=dict(s1)
            for n,p in s2.items(): s[n]=s.get(n,0)+p
            c=c1*c2; i=s.pop('I',0)%4
            if i>1: c=-c
            if i%2: s['I']=1
            u=(c,{n:p for n,p in s.items() if p},t1+t2)
            if order(u)<2: out.append(u)
    return out
def scale(a,k): return [(c*Fr(k),s,t) for c,s,t in a]
def add(*a): return [t for x in a for t in x]
def sc(**k): return [(Fr(1),dict(k),())]
def num(k): return [(Fr(k),{},())]
def ten(n,*i,conj=0): return [(Fr(1),{},((n,conj,tuple(i)),))]
def conj(a): return [((-c if s.get('I') else c),s,tuple((n,1-k if n!='delta' else 0,i) for n,k,i in t)) for c,s,t in a]
def rename(a,m):
    """rename the external indices with m and give fresh names to the summed ones"""
    out=[]
    for c,s,t in a:
        d=dict(m); u=[]
        for n,k,i in t:
            for q in i:
                if q not in d: d[q]=new()
            u.append((n,k,tuple(d[q] for q in i)))
        out.append((c,s,tuple(u)))
    return out
def at(a,*idx): return rename(a,{'d%d'%(k+1):q for k,q in enumerate(idx)})
def subst(a,ten_rules={},sc_rules={}):
    """replace tensors (rule: name -> polynomial with external d1..) and scalars (positive powers)"""
    out=[]
    for c,s,t in a:
        s2=dict(s); r=[(c,{},())]
        for n in list(s2):
            if n in sc_rules:
                p=s2.pop(n); assert p>0,(n,p)
                for _ in range(p): r=mul(r,sc_rules[n])
        r=mul(r,[(Fr(1),s2,())])
        for n,k,i in t:
            if n in ten_rules:
                q=ten_rules[n]; r=mul(r,at(conj(q) if k else q,*i))
            else: r=mul(r,[(Fr(1),{},((n,k,i),))])
            if not r: break
        out+=r
    return out
def deriv(a,direction):
    """directional derivative: sum over b of (d a/d b) V_b, with V given as polynomials with external indices"""
    out=[]
    for c,s,t in a:
        for n,p in s.items():
            if n in direction and direction[n]:
                s2=dict(s); s2[n]=p-1
                if not s2[n]: del s2[n]
                out+=mul([(c*p,s2,t)],direction[n])
        for j,(n,k,i) in enumerate(t):
            if n in direction and direction[n]:
                V=direction[n]; out+=mul([(c,s,t[:j]+t[j+1:])],at(conj(V) if k else V,*i))
    return out
# --- canonical form: chains of Yukawa matrices between the slots of the coefficient and the external indices
FLIP=lambda w:tuple((l[:-1] if l.endswith('^') else l+'^') for l in reversed(w))
PERMS={}
def perms(n):
    if n not in PERMS:
        P={(0,1,2,3)} if n in HERM4 else None
        if P:
            gen=[]
            if n in SYM4: gen.append((2,3,0,1))
            if n in FIERZ: gen.append((2,1,0,3))
            while True:
                Q=P|{tuple(p[g[k]] for k in range(4)) for p in P for g in gen}
                if Q==P: break
                P=Q
        PERMS[n]=sorted(P) if P else None
    return PERMS[n]
def nodelta(t):
    t=list(t)
    while True:
        for j,(n,k,i) in enumerate(t):
            if n=='delta':
                a,b=i
                if a==b: raise ValueError('delta trace')
                if a[0]=='d' and b[0]=='d': continue
                if a[0]=='d': a,b=b,a              # replace a by b
                t.pop(j); t=[(m,q,tuple(b if x==a else x for x in l)) for m,q,l in t]; break
        else: return t
def canon(t):
    """key of a product of tensors"""
    t=nodelta(t); C=None; Y=[]
    ends={}
    ee=[]
    for n,k,i in t:
        if n=='delta': ee.append((min(i),max(i),())); continue
        if isC(n):
            assert C is None
            if k and n in HERM2: k=0; i=(i[1],i[0])
            if k and n in HERM4: k=0; i=(i[1],i[0],i[3],i[2])
            C=(n,k,i)
        else:
            j=len(Y); Y.append((n,k,i)); ends.setdefault(i[0],[]).append(('Y',j,0)); ends.setdefault(i[1],[]).append(('Y',j,1))
    used=set()
    def walk(q,frm=None):
        w=[]
        while True:
            nx=[e for e in ends.get(q,[]) if e[1] not in used]
            if not nx: return tuple(w),q
            _,j,s=nx[0]; used.add(j); n,k,i=Y[j]
            w.append(n[1]+('+' if k else '')+('^' if s!=k else '')); q=i[1-s]
    def slots(i):
        nonlocal used
        used=set(); r=[]; pos={}
        for a,q in enumerate(i):
            if a in pos: r.append(('b',pos[a])); continue
            w,e=walk(q)
            if e[0]=='d': r.append(('e',e,w)); continue
            m=[b for b in range(a+1,len(i)) if i[b]==e and b not in pos]
            assert m,(t,i,e); pos[m[0]]=a; r.append(('s',m[0],w))
        return tuple(r)
    best=()
    if C:
        n,k,i=C; P=perms(n)
        best=min(slots(tuple(i[p] for p in q)) for q in P) if P else slots(i)
        slots(i)                                   # leaves 'used' filled
    ext=sorted({q for n,k,i in Y for q in i if q[0]=='d'})
    for q in ext:
        if any(e[1] not in used for e in ends[q]):
            w,e=walk(q); assert e[0]=='d',(t,)
            ee.append((q,e,w) if q<e else (e,q,FLIP(w)))
    tr=[]
    for j in range(len(Y)):
        if j in used: continue
        w,e=walk(Y[j][2][0]); assert e==Y[j][2][0]
        tr.append(min(v[r:]+v[:r] for v in (w,FLIP(w)) for r in range(len(w))))
    return (C[0],C[1],best) if C else None,tuple(sorted(ee)),tuple(sorted(tr))
def letter(l): return {'u':'Yu','d':'Yd','e':'Ye'}[l[0]],int('+' in l),'^' in l
def chain(w,a,b):
    """tensors of a chain from index a to index b"""
    if not w: return [('delta',0,(a,b))]
    q=[a]+[new() for _ in w[1:]]+[b]; o=[]
    for m,l in enumerate(w):
        n,k,T=letter(l); i=(q[m],q[m+1])
        o.append((n,k,i if bool(k)==T else i[::-1]))   # k=0: Y (forward) or Y^T (reversed); k=1: Y+ = Y*_{ba}, Y+^T = Y*_{ab}
    return o
def flat(key):
    """tensors of a key"""
    C,ee,tr=key; t=[]
    if C:
        n,k,sl=C; i=[None]*len(sl)
        for a,s in enumerate(sl):
            if s[0]=='e':
                if s[2]: i[a]=new(); t+=chain(s[2],i[a],s[1])
                else: i[a]=s[1]
            elif s[0]=='s':
                i[a]=new()
                if s[2]: i[s[1]]=new(); t+=chain(s[2],i[a],i[s[1]])
                else: i[s[1]]=i[a]
        t.append((n,k,tuple(i)))
    for a,b,w in ee: t+=chain(w,a,b)
    for w in tr:
        q=new(); c=chain(w,q,'@'); t+=[(n,k,tuple(q if x=='@' else x for x in i)) for n,k,i in c]
    return tuple(t)
def collect(a):
    """sum equal terms; returns a polynomial in canonical form"""
    D={}
    for c,s,t in a:
        k=(tuple(sorted(s.items())),canon(t)); D[k]=D.get(k,0)+c
    r=[(c,dict(s),flat(k)) for (s,k),c in sorted(D.items(),key=lambda x:repr(x[0])) if c]
    check(r); return r
def check(a):
    """same external indices, d1..dn once each, in every term; summed indices twice"""
    E=set()
    for c,s,t in a:
        n={}
        for _,_,i in t:
            for q in i: n[q]=n.get(q,0)+1
        e=sorted(q for q in n if q[0]=='d'); E.add(tuple(e))
        assert all(k==(1 if q[0]=='d' else 2) for q,k in n.items()) and e==['d%d'%(k+1) for k in range(len(e))],(c,s,t)
    assert len(E)<2,E
def keyed(a):
    D={}
    for c,s,t in a:
        k=(tuple(sorted(s.items())),canon(t)); D[k]=D.get(k,0)+c
    return {k:c for k,c in D.items() if c}
