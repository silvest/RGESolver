"""Stored form of the results, in the working folder. save(): warsaw.pkl -> warsaw.json.gz (for programs) and warsaw.txt.gz (for reading); load(): back to the polynomials of algebra.py.
JSON term: [coefficient, {coupling: power}, [traces], [name, conjugated, slots] or null, [[ext, ext, chain], ...]]; notation in README.md"""
import json,gzip,pickle
from algebra import *
from names import *
R='.'
tup=lambda x:tuple(tup(y) for y in x) if isinstance(x,(list,tuple)) else x
def load(basis='warsaw'):
    J=json.load(gzip.open('%s/%s.json.gz'%(R,basis),'rt'))['beta']
    return {n:{int(h):[(Fr(c),s,flat((tup(C) if C else None,tup(ee),tup(tr)))) for c,s,tr,C,ee in p] for h,p in v.items()} for n,v in J.items()}
def word(w): return ' '.join((n+('*' if k and T else '^T' if T else '+' if k else '')) for n,k,T in map(letter,w))
def text(c,s,t):
    C,ee,tr=canon(t); o=[str(c)]+[n if p==1 else '%s^%d'%(n,p) for n,p in s.items()]+['Tr[%s]'%word(w) for w in tr]
    if C:
        n,k,sl=C; i=[None]*len(sl); f=[]; a=iter('abcdefgh'); X=dict(d1='p',d2='r',d3='s',d4='t')
        for m,q in enumerate(sl):
            if q[0]=='b': continue
            if q[0]=='e' and not q[2]: i[m]=X[q[1]]; continue
            i[m]=next(a)
            if q[0]=='e': f.append('(%s)_%s%s'%(word(q[2]),i[m],X[q[1]]))
            elif q[2]: i[q[1]]=next(a); f.append('(%s)_%s%s'%(word(q[2]),i[m],i[q[1]]))
            else: i[q[1]]=i[m]
        o+=[n+('*' if k else '')+'_'+''.join(i)]+f
    X=dict(d1='p',d2='r',d3='s',d4='t'); o+=['(%s)_%s%s'%(word(w),X[a],X[b]) if w else 'delta_%s%s'%(X[a],X[b]) for a,b,w in ee]
    return ' '.join(o)
def save():
    for basis in ('warsaw',):
        O=pickle.load(open(basis+'.pkl','rb')); J={n:{h:[[str(c),s]+[[*canon(t)][2],[*canon(t)][0],[*canon(t)][1]] for c,s,t in p] for h,p in v.items()} for n,v in O.items()}
        info='d(x)/d(ln mu) = beta1/(16 pi^2) + beta2/(16 pi^2)^2; conventions of RGESolver; symbols xdip = s_dip*(xi_rp-1) and pdfY: see README.md'
        with open('%s/%s.json.gz'%(R,basis),'wb') as f: f.write(gzip.compress(json.dumps({'info':info,'beta':J},separators=(',',':')).encode(),mtime=0))
        with open('%s/%s.txt.gz'%(R,basis),'wb') as f: f.write(gzip.compress(('# '+info+'\n'+''.join('\n## %s, %s loop%s\n'%(n,('one','two')[h-1],'s'*(h-1))+''.join(('' if c<0 else '+')+text(c,s,t)+'\n' for c,s,t in v[h]) for n,v in O.items() for h in (1,2))).encode(),mtime=0))
        L=load(basis); assert all(keyed(L[n][h])==keyed(O[n][h]) for n in O for h in (1,2)); print(basis,'stored and read back without differences')
if __name__=='__main__': save()
