"""reduction of the beta functions of warsaw.json.gz: terms related by hermitian conjugation or by the flavour symmetry are written once"""
from fractions import Fraction as Fr
from collections import defaultdict
from store import load; from names import *; import algebra as A; from algebra import canon,conj,at,flat,FLIP

def group(n):
    """symmetries of the coefficient n: list of (complex conjugation, new external indices)"""
    r=rank(n); d=lambda p:tuple('d%d'%(i+1) for i in p)
    if r==0: return [(0,()),(1,())]
    if n in A.HERM2: return [(0,d((0,1))),(1,d((1,0)))]
    if n in A.HERM4: return [x for p in A.perms(n) for x in ((0,d(p)),(1,d((p[1],p[0],p[3],p[2]))))]
    return [(0,d(range(r)))]
def act(k,q,st):
    p=[(Fr(1),{},flat((st[0],st[1],())))]; p=conj(p) if k else p; return canon((at(p,*q) if q else p)[0][2])[:2]
def order(st):
    """which member of a set of equivalent structures is written"""
    C,ee=st; w=tuple(q[2] for q in C[2] if q[0]!='b') if C else (); P=(('d3','d4'),('d1','d4'),('d2','d3'),('d1','d2'),('d1','d3'),('d2','d4'))
    return (bool(C and C[1]),)+((P.index(ee[-1][:2]),repr(ee[-1][2])) if ee else (0,''))+(C[0] if C else '',repr(w),repr(st))
def reduce(n,poly):
    """[(structure, {(couplings, traces, i): coefficient})]: beta function = sum over the symmetries of these terms. Stops if the result does not have the symmetry"""
    S=defaultdict(dict); G=group(n); out=[]; done=set()
    for c,s,t in poly:
        C,ee,tr=canon(t); s=dict(s); i=s.pop('I',0); S[(C,ee)][(tuple(s.items()),tr,i)]=c
    for st in S:
        if st in done: continue
        O={act(k,q,st):k for k,q in G}
        for z,k in O.items(): assert S.get(z)=={x:(-c if k and x[2] else c) for x,c in S[st].items()},(n,st,z)
        done|=set(O); z=min(O,key=order); w=Fr(len(O),len(G)); out.append((z,{x:c*w for x,c in S[z].items()}))
    return sorted(out,key=lambda x:order(x[0]))
L={'u':'u','u+':'U','d':'d','d+':'D','e':'e','e+':'E'}; X=dict(d1='p',d2='r',d3='s',d4='t')
def mat(w,i,j):
    if w and w[0][-1]=='^': w,i,j=FLIP(w),j,i
    return (''.join(L[l] for l in w) or '1')+'_'+i+j
def tensors(st):
    C,ee=st; o=[]
    if C:
        n,k,sl=C; i=[None]*len(sl); f=[]; new=iter('abcd')
        for m,q in enumerate(sl):
            if q[0]=='b': continue
            i[m]=X[q[1]] if q[0]=='e' and not q[2] else next(new)
            if q[0]=='e':
                if q[2]: f.append(mat(q[2],i[m],X[q[1]]))
            else:
                i[q[1]]=next(new) if q[2] else i[m]
                if q[2]: f.append(mat(q[2],i[m],i[q[1]]))
        o=[n+'*'*k+('_'+''.join(i) if i else '')]+f
    return ' '.join(o+[mat(w,X[p],X[q]) for p,q,w in ee]) or '1'
def factor(p):
    o=''
    for (s,tr,i),c in sorted(p.items(),key=repr):
        f=[str(abs(c))] if abs(c)!=1 else []; f+=[n if q==1 else '%s^%d'%(n,q) for n,q in sorted(s)]+['i']*i+['tr(%s)'%''.join(L[l] for l in w) for w in tr]
        o+=(' - ' if c<0 else ' + ' if o else '')+(' '.join(f) or '1')
    return o.strip().replace('- ','-',1) if o.startswith(' - ') else o
