"""Step 2: Mainz -> Warsaw (App. A of 2601.19974 written with RGESolver's conventions), including the one-loop shift of the tensor operator.
The dipole terms of that shift carry the symbol xdip = s_dip*(xi_rp - 1):
  s_dip = +1: signs for D = d + i g A (used here);  s_dip = -1: as printed in (A.10). Open question for the authors."""
import pickle
from algebra import *
from names import *
H=Fr(1,2)
S=lambda n:sc(**{n:1})
# (name in Warsaw, name in Mainz, factor)   c = factor * C ; Eqs. (A.4)-(A.5)
GC=[('CG','cG',1,{'g3':3}),('CGtilde','cGt',1,{'g3':3}),('CW','cW',1,{'g2':3}),('CWtilde','cWt',1,{'g2':3}),
    ('CHG','cHG',1,{'g3':2}),('CHGtilde','cHGt',1,{'g3':2}),('CHW','cHW',1,{'g2':2}),('CHWtilde','cHWt',1,{'g2':2}),
    ('CHB','cHB',1,{'g1':2}),('CHBtilde','cHBt',1,{'g1':2}),('CHWB','cHWB',H,{'g1':1,'g2':1}),('CHWtildeB','cHWtB',H,{'g1':1,'g2':1})]
for f in 'eud':
    GC+=[('C%sW'%f,'c%sW'%f,H,{'g2':1}),('C%sB'%f,'c%sB'%f,1,{'g1':1})]
    if f!='e': GC.append(('C%sG'%f,'c%sG'%f,1,{'g3':1}))
SAME=[('CHD','cHD2'),('CHe','cHe'),('CHu','cHu'),('CHd','cHd'),('CHud','cHud'),('Cll','cll'),('Cee','cee'),('Cuu','cuu'),('Cdd','cdd'),('Ceu','ceu'),('Ced','ced'),
      ('Cle','cle'),('Clu','clu'),('Cld','cld'),('Cqe','cqe'),('Cledq','cledq')]
SU2=['Hl','Hq','qq','lq']; SU3=['ud','qu','qd','quqd']
def var(n,*i):
    r=rank(n); i=i or tuple('d%d'%(k+1) for k in range(r)); return ten(n,*i) if r else S(n)
def maps():
    """fwd[w] = Warsaw coefficient as polynomial in the Mainz ones and the SM couplings; inv[m] = the inverse, at tree level"""
    f={};v={}
    for w,m,k,p in GC: f[w]=mul(var(m),[(Fr(k),dict(p),())]); v[m]=mul(var(w),[(1/Fr(k),{n:-q for n,q in p.items()},())])
    for w,m in SAME: f[w]=var(m); v[m]=var(w)
    for x in SU2: a,b='c%s1'%x,'c%s2'%x; A1,A3='C%s1'%x,'C%s3'%x; f[A1]=add(var(a),scale(var(b),H)); f[A3]=scale(var(b),H); v[b]=scale(var(A3),2); v[a]=add(var(A1),scale(var(A3),-1))
    for x in SU3: a,b='c%s1'%x,'c%s2'%x; A1,A8='C%s1'%x,'C%s8'%x; f[A1]=add(var(a),scale(var(b),Fr(1,3))); f[A8]=scale(var(b),2); v[b]=scale(var(A8),H); v[a]=add(var(A1),scale(var(A8),-Fr(1,6)))
    f['CHbox']=scale(S('cHD1'),H); v['cHD1']=scale(S('CHbox'),2)
    f['CH']=add(S('cH'),scale(mul(S('lambda'),S('cHD1')),2)); v['cH']=add(S('CH'),scale(mul(S('lambda'),S('CHbox')),-4))
    for q in 'eud':
        yd=ten('Y'+q,'d2','d1',conj=1); f['C%sH'%q]=add(var('c%sH'%q),scale(mul(yd,S('cHD1')),H)); v['c%sH'%q]=add(var('C%sH'%q),scale(mul(yd,S('CHbox')),-1))
    f['Clequ3']=scale(ten('cluqe','d1','d4','d3','d2'),-Fr(1,8)); v['cluqe']=scale(ten('Clequ3','d1','d4','d3','d2'),-8)
    f['Clequ1']=add(var('clequ'),scale(ten('cluqe','d1','d4','d3','d2'),-H)); v['clequ']=add(var('Clequ1'),scale(var('Clequ3'),-4))
    return f,v
def delta():
    """one-loop shift of the Warsaw coefficients, Eq. (A.10) with RGESolver's conventions: C = Mainz coefficient cluqe^{prst} = -8 Clequ3^{ptsr}"""
    C=lambda p,r,s,t:scale(ten('Clequ3',p,t,s,r),-8); Y=lambda y,a,b:ten(y,a,b)     # (Y_paper^+)^{ab} = [Y]_{ab}
    g=lambda a,b,c:[(Fr(a),{'g1':2},()),(Fr(b),{'g2':2},()),(Fr(c),{'g3':2},())]
    h=lambda x:add(x,conj(at(x,'d2','d1','d4','d3'))); m=lambda *a:__import__('functools').reduce(mul,a); d={}
    d['Clequ1']=mul(g(Fr(85,72),Fr(15,8),-Fr(7,3)),C('d1','d4','d3','d2'))
    d['Clequ3']=mul(g(-Fr(25,288),-Fr(3,32),Fr(1,12)),C('d1','d4','d3','d2'))
    d['Ceu']=h(scale(m(Y('Ye','d1','p'),Y('Yu','d3','s'),C('p','d4','s','d2')),-Fr(1,8)))          # Q_eu^{utvr}
    d['Clu']=h(scale(m(Y('Ye','t','d2'),Y('Yu','d3','s'),C('d1','d4','s','t')),-Fr(3,16)))         # Q_lu^{puvr}
    d['Cqe']=h(scale(m(Y('Ye','d3','p'),Y('Yu','r','d2'),C('p','r','d1','d4')),-Fr(3,16)))         # Q_qe^{svut}
    lq=m(Y('Ye','t','d2'),Y('Yu','r','d4'),C('d1','r','d3','t'))                                   # Q_lq^{pusv}
    d['Clq1']=h(scale(lq,-Fr(1,32))); d['Clq3']=h(scale(lq,Fr(1,32)))
    d['Cledq']=scale(m(Y('Yd','d3','s'),Y('Yu','r','d4'),C('d1','r','s','d2')),Fr(1,4))            # Q_ledq^{ptuv}
    dip=m([(Fr(1),{'xdip':1},())],Y('Yu','r','s'),C('d1','r','s','d2'))
    d['CeW']=mul(dip,[(-Fr(3,8),{'g2':1},())]); d['CeB']=mul(dip,[(Fr(5,8),{'g1':1},())])          # opposite to the printed (A.10) for s_dip = +1
    return {k:collect(x) for k,x in d.items()}
def sm(p): return [t for t in p if order(t)==0]
def translate(B):
    f,v=maps(); lamM=add(S('lambda'),scale(mul(S('mh2'),S('CHbox')),-1))            # lambda_Mainz = lambda - mh2 CHbox
    tr={m:p for m,p in v.items() if rank(m)}; sr={m:p for m,p in v.items() if not rank(m)}; out={x:{} for x in SM+WARSAW}
    for h in (1,2):
        b={}
        for r in SM+MAINZ:
            b[r]=add(subst(sm(B[r][h]),{},{'lambda':lamM}),subst([t for t in B[r][h] if order(t)],tr,sr))
        for x in SM: out[x][h]=b[x]
        d={x:sm(b[x]) for x in SM}
        for w in WARSAW:                      # dc/dt = (dc/dC) beta_C + C (dR/dg) beta_g
            p=add(deriv(f[w],{m:b[m] for m in MAINZ}),subst(deriv(f[w],d),tr,sr)); out[w][h]=collect(p)
        out['lambda'][h]=add(b['lambda'],mul(d['mh2'],S('CHbox')),mul(S('mh2'),out['CHbox'][h]))
        for x in SM: out[x][h]=collect(out[x][h])
    D=delta(); b1={x:out[x][1] for x in out}
    for x in out:                             # + (d delta/d g) beta1 - (d beta1/d c) delta, Eq. (B.20)
        out[x][2]=collect(add(out[x][2],deriv(D.get(x,[]),b1),scale(deriv(b1[x],D),-1)))
    return out
if __name__=='__main__':
    O=translate(pickle.load(open('mainz.pkl','rb'))); pickle.dump(O,open('warsaw.pkl','wb'))
    neg=[(x,t) for x,p in O.items() for h in p for t in p[h] if any(q<0 for q in t[1].values())]
    print('Warsaw basis: terms at one loop',sum(len(p[1]) for p in O.values()),', at two loops',sum(len(p[2]) for p in O.values()),
          ', of them with xi_rp',sum('xdip' in t[1] for p in O.values() for t in p[2]),', with negative powers of couplings',len(neg),neg[:3])
