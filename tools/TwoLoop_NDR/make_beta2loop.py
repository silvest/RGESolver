"""warsaw.json.gz -> BetaFunction2Loop_NDR.cpp or, with --loop 1, BetaFunction.cpp: beta functions as explicit C++ formulas"""
import os,sys,argparse,re
ap=argparse.ArgumentParser(); ap.add_argument('-o'); ap.add_argument('--loop',type=int,choices=(1,2),default=2); ap.add_argument('--rounds',type=int,default=150); ap.add_argument('--seed',type=int,default=0); A_=ap.parse_args()
ONE=A_.loop==1; FILE='BetaFunction' if ONE else 'BetaFunction2Loop_NDR'; A_.o=A_.o or FILE+'.cpp'
from shared_products import *
HERE=os.path.dirname(os.path.abspath(__file__))
CLS={}; ORDER=[]
for names,c in (("g2 g1 g3 lambda mh2",0),("Yu Yd Ye",1),("CG CGtilde CW CWtilde CH CHbox CHD CHG CHB CHW CHWB CHGtilde CHBtilde CHWtilde CHWtildeB",0),("CuH CdH CeH CeW CeB CuG CuW CuB CdG CdW CdB",1),("CHl1 CHl3 CHe CHq1 CHq3 CHu CHd",2),("CHud",1),("Cll Cqq1 Cqq3",6),("Clq1 Clq3",7),("Cee",8),("Cuu Cdd",6),("Ceu Ced Cud1 Cud8 Cle Clu Cld Cqe Cqu1 Cqu8 Cqd1 Cqd8",7),("Cledq Cquqd1 Cquqd8 Clequ1 Clequ3",5)):
    for x in names.split(): CLS[x]=c; ORDER.append(x)
RK={0:0,1:2,2:2,5:4,6:4,7:4,8:4}
# func and beta2 do not set f to zero first, so that every output needs a beta function
def complete(missing,where):
    if missing: sys.exit('%s not written, beta functions missing in %s: %s'%(A_.o,where,', '.join(missing)))
INPUT=load('warsaw'); complete([n for n in ORDER if A_.loop not in INPUT.get(n,{})],'warsaw.json.gz')
ten,mats,nums=build(A_.loop)
isSM=lambda n:n in ('g1','g2','g3','lambda','mh2','Yu','Yd','Ye')
Z=('',0); IDX='prst'
WORDS=set(); WT=set(); MEM_M={}; MEM_T={}; MEM_N={}; TRW=set(); USED={}      # members needed
def word(w,t=0):
    """name of the matrix of an oriented word, transposed if its orientation differs from t"""
    v,o=w
    if not v: return 'one'
    WORDS.add(v)
    if o!=t: WT.add(v); return v+'_T'
    return v
def sname(c):
    """name of a source (coefficient, trace, transposes)"""
    if c[0]=='C': n=c[1]+'_c'*c[2]; tr=c[3]
    else:
        _,n0,cj,i,j,w,tr=c; n='%s_tr%d%d%s'%(n0+'_c'*cj,i,j,(w[0]+'x'*w[1]) or '1')
        MEM_M[n]=('trace',n0+'_c'*cj,i,j,w); USED.setdefault((n0,cj),1)
    if c[0]=='C': USED.setdefault((c[1],c[2]),1)
    if tr: MEM_M[n+'_T']=('T',n); n+='_T'
    return n
def xname(base,X): return base+''.join('_'+IDX[k]+X[k][0]+'x'*X[k][1] for k in range(4) if X[k][0])
def nname(s):
    n,cj,pr=s[1],s[2],s[3:]; b=n+'_c'*cj; USED.setdefault((n,cj),1); nm='n_'+b+''.join('_%d%d%s'%(i,j,(w[0]+'x'*w[1]) or '1') for i,j,w in pr)
    if len(pr)==1: MEM_N[nm]=(b,pr[0][2])
    else:
        (i,j,w),(k,l,w2)=pr; m=[('K',n,cj,i,j,w,0),w2]; MEM_N[nm]=(sname(m[0]),w2)
    return nm
# ---- polynomials
def poly(p,V):
    """real and imaginary parts of a polynomial, as C++ text ('' if zero); V collects the variables used"""
    out=['','']
    for (s,tr,i),c in sorted(p.items(),key=repr):
        f=[]; a=abs(c); num=('%d.'%a.numerator if a.denominator==1 else '%d./%d.'%(a.numerator,a.denominator))
        for n,q in sorted(s): v=n if q==1 else '%s_%d'%(n,q); V.add(v); f.append(v)
        for w in tr: v=''.join(L[l] for l in w); TRW.add(v); V.add('tr_'+v); f.append('tr_'+v)
        t='*'.join(([num] if a!=1 or not f else [])+f); o=out[i]; out[i]=o+(('-' if not o else ' - ') if c<0 else ('' if not o else ' + '))+t
    return out
def par(t): return '('+t+')' if ' + ' in t or ' - ' in t else t
def prod(t,x): return x if t=='1.' else '-'+x if t=='-1.' else par(t)+'*'+x
def join(ts):
    o=''
    for t in ts: o+=t if not o else (' - '+t[1:] if t[0]=='-' else ' + '+t)
    return o
def asum(out,ind,A,kind,terms,V,first):
    """A (+)= sum of polynomial * array; returns whether A has been written"""
    re_=[]; im=[]
    for x,p in terms:
        a,b=poly(p,V)
        if a: re_.append(prod(a,x+'[k]'))
        if b: im.append(prod(b,x+'[k]'))
    if re_: out.append('%s%s%s(%s, %s)'%(ind,'SET' if first else 'ADD',kind,A,join(re_)))
    elif first: out.append('%szero(%s);'%(ind,A))
    if im: out.append('%sADDI%s(%s, %s)'%(ind,kind,A,join(im)))
class Block:
    """code for the sums over the contractions of a set of topologies, with the products chosen by plan()"""
    def __init__(s,terms,kind,base,**kw):
        s.kind=kind; s.terms=terms; s.base=base; r=plan(terms,**kw); s.ch,s.nodes=r[4],r[5]; s.info=r[1:4]; s.tree=defaultdict(lambda:{'P':[], 'W':defaultdict(list), 'X':[]})
        for (t,c,w),o in sorted(s.ch.items(),key=repr):
            p=terms[t][c][w]
            for f in o[0]:
                if f[0]=='X':
                    q=(f[2],f[3])
                    if q not in s.tree[f[1]]['X']: s.tree[f[1]]['X'].append(q)
                elif f[0]=='P': s.tree[f[1]]['P'].append((f[2],f[3],p))
                else: s.tree[f[1]]['W'][f[2],f[3],f[4]].append((w[f[4]],p))
    def emit(s,out,ind,a,A,V,first,depth=0):
        """accumulate the node a of the tree in the array A"""
        n=s.tree[a]
        if n['P'] or (first and not n['W'] and not n['X']): asum(out,ind,A,s.kind,[(xname(s.base(c),X),p) for c,X,p in n['P']],V,first); first=False
        def st():
            nonlocal first
            r='setslot' if first else 'slot'; first=False; return r
        for (c,X,m),ws in sorted(n['W'].items(),key=repr):
            x=xname(s.base(c),X); o={w[1] for w,p in ws if w[0]}; t=1 if o=={1} else 0
            if len(ws)==1 and s.simple(ws[0][1]): out.append('%s%s%s<%d>(%s, %s, %s);'%(ind,st(),'T'*t,m,A,x,word(ws[0][0],t))); continue
            asum(out,ind,'m','M',[(word(w,t),p) for w,p in ws],V,True); out.append('%s%s%s<%d>(%s, %s, m);'%(ind,st(),'T'*t,m,A,x))
        for m,w in n['X']:
            B='%s%d'%('xyzw'[depth],0); B='xyzw'[depth]; out.append('%s{ %s %s;'%(ind,{'T':'Ten','M':'Mat'}[s.kind],B)); s.emit(out,ind+'  ',a+((m,w),),B,V,True,depth+1)
            out.append('%s  %s%s<%d>(%s, %s, %s); }'%(ind,st(),'T'*w[1],m,A,B,word(w,w[1])))
    @staticmethod
    def simple(p): return p=={((),(),0):1}
    def products(s,out,ind):
        """the products used more than once"""
        done=set(); N=sorted(s.nodes,key=lambda X:(repr(X[0]),len(nn(X[1])),X[1]))
        for c,X in N:
            j=[m for m in nn(X) if len(nn(X))==1 or (c,wo(X,(m,))) in s.nodes][-1]; t=X[j][1]; x=xname(s.base(c),X)
            out.append('%ssetslot%s<%d>(%s, %s, %s);'%(ind,'T'*t,j,x,xname(s.base(c),wo(X,(j,))),word(X[j],t))); (MEM_T if s.kind=='T' else MEM_X)[x]=1
MEM_X={}
def cname(c): USED.setdefault(c,1); return c[0]+'_c'*c[1]
tt={t:{c:dict(v) for c,v in d.items()} for t,d in ten.items()}
BT=Block(tt,'T',cname,rounds=A_.rounds,seed=A_.seed) if tt else None
# matrix targets: sums over sources; SM beta functions: part without coefficients apart
mt={}; zs=defaultdict(lambda:defaultdict(list))
for t,d in mats.items():
    for k,p in d.items():
        if len(k)==3: mt.setdefault(t,{}).setdefault(k[0],{})[(k[1],k[2],Z,Z)]=p
        else: zs[t,isSM(t[0]) and k[0]==('S',)][k[1]].append((k[0],p))
BM=Block(mt,'M',sname,rounds=max(20,A_.rounds//4),seed=A_.seed,AX=.18)
def numsum(terms,V):
    """sum of polynomial * number -> real and imaginary parts"""
    r=[];i=[]
    for s,p in terms:
        a,b=poly(p,V)
        if s[0]=='S':
            x=s[1] if len(s)>1 else None
            if x: V.add(x)
            f=(lambda t:prod(t,x)) if x else (lambda t:t)
            if a: r.append(f(a))
            if b: i.append(f(b))
        else:
            n=nname(s)
            if a: r.append(prod(a,n+'.r')); i.append(prod(a,n+'.i'))
            if b: t=prod(b,n+'.i'); r.append(t[1:] if t[0]=='-' else '-'+t); i.append(prod(b,n+'.r'))
    fix=lambda ts:join(ts)
    return fix(r) or '0.',fix(i) or '0.'
def negfix(s): return s.replace('--','').replace('- -','+ ')
def matrix(out,ind,t,A,V,sm):
    """matrix target t in the array A"""
    f=True
    if not sm and t in mt: BM.emit(out,ind,(t,),A,V,True); f=False
    if f: out.append('%szero(%s);'%(ind,A))
    for w,terms in sorted(zs[t,sm].items(),key=repr) if (t,sm) in zs else []:
        r,i=numsum(terms,V); r,i=negfix(r),negfix(i)
        out.append('%saddz%s(%s, %s, %s%s);'%(ind,'' if w[0] else '1',A,r,i,', '+word(w,0) if w[0] else ''))
FUN=[]
def function(name,body,V,comment=''):
    P=[v for v in sorted(V) if v]; o=['void %s(double *f)%s'%(name,comment),'{']
    if P: o.append('    const double '+', '.join('%s = c.%s'%(v,v) for v in P)+';')
    s='\n'.join(body); loc=[x for x in ('Mat a','Mat m') if re.search(r'\b%s\b'%x[-1],re.sub(r'\bf\b','',s))]
    if loc: o.append('    '+'; '.join(loc)+';')
    FUN.append('\n'.join(o+body+['}']))
def has_terms(n,sm):
    """does the input have terms for this function? SM beta functions: part without coefficients (sm) or with them"""
    return any(not isSM(n) or (A.order(t)==0)==sm for t in INPUT[n][A_.loop])
ZERO=[]
def nothing(n,sm,add):
    """beta function without formulas: an explicit zero if the input has no terms for it, otherwise None"""
    if add or has_terms(n,sm): return None
    ZERO.append(n); ro=RK[CLS[n]]; x='b' if ro==4 else 'a'
    function('beta_'+n,['    f[layout().C[i%s].comp[0].re] = 0.;'%n] if ro==0 else ['    Ten b;']*(ro==4)+['    zero(%s);'%x,'    store(f, i%s, %s);'%(n,x)],set()); return 'beta_'+n
def beta(n,sm=False,add=False):
    V=set(); out=[]; ro=RK[CLS[n]]; ind='    '; nm='beta_'+n+('_dim6' if add else '')
    if ro==0:
        it=[(s,p) for s,p in nums[n].items() if (s==('S',))==sm or not isSM(n)]
        if not it: return nothing(n,sm,add)
        r,_=numsum(it,V); out.append('    f[layout().C[i%s].comp[0].re] %s= 2.*(%s);'%(n,'+' if add else '',negfix(r)))
    elif ro==2:
        t=(n,None,None)
        if (t,sm) not in zs and (sm or t not in mt): return nothing(n,sm,add)
        matrix(out,ind,t,'a',V,sm); out.append('    store(f, i%s, a%s);'%(n,', true' if add else ''))
    else:
        perms=defaultdict(list)
        for t in tt:
            if t[0]==n: perms[t[1]].append(('T',t))
        for t in sorted(set(k for k in list(mt)+[q[0] for q in zs]) ,key=repr):
            if t[0]==n and t[1]:
                x0,x1,i,j=t[1]; rev=x0!=0; perms[(i,j,x0,x1) if rev else (x0,x1,i,j)].append(('O',t,rev))
        if not perms: return nothing(n,sm,add)
        ident=(0,1,2,3); out.append('    Ten b;'); first=True; many=set(perms)-{ident}
        if many: out.append('    Ten s;')
        for e in sorted(perms,key=lambda e:(e!=ident,e)):
            S='b' if e==ident else 's'; ff=True; items=sorted(perms[e],key=repr,reverse=True)
            for it in items:
                if it[0]=='T': BT.emit(out,ind,(it[1],),S,V,ff)
                else:
                    if ff: out.append('    zero(%s);'%S)
                    matrix(out,ind,it[1],'a',V,False); w=it[1][2]
                    out.append('    outer%s(%s, %s);'%(('' if w[0] else '1r' if it[2] else '1'),S,('a' if not w[0] else word(w,0)+', a' if it[2] else 'a, '+word(w,0))))
                ff=False
            if e!=ident:
                if first and ident not in perms: out.append('    zero(b);')
                out.append('    permute<%d, %d, %d, %d>(b, s);'%e)
            first=False
        out.append('    store(f, i%s, b);'%n)
    function(nm,out,V); return nm
SMn=[n for n in ORDER if isSM(n)]; call_sm=[beta(n,True) for n in SMn]; call_6=[beta(n,False,True) for n in SMn]; call=[beta(n) for n in ORDER if not isSM(n)]
prodT=[]; prodM=[]; BM.products(prodM,'    '); BT and BT.products(prodT,'    ')
# ---- numbers, traces, words
def ltr(w): return w[:-1],w[-1]
tw=set()
for w in list(WORDS)+list(TRW):
    while w: tw.add(w); w=w[:-1]
for k,v in list(MEM_M.items())+[(k,('N',)+v) for k,v in MEM_N.items()]:
    w=v[4] if v[0]=='trace' else v[2] if v[0]=='N' else Z; w=w[0]
    while w: tw.add(w); w=w[:-1]
tw|=set('uUdDeE'); long_=sorted((w for w in tw if len(w)>1),key=lambda w:(len(w),w))
o=[]; o.append('struct Work {\n    struct { double ')
pw=set();
for f in FUN:
    m=re.search(r'const double (.*);',f)
    if m: pw|={x.split(' = ')[0] for x in m.group(1).split(', ')}
powers=sorted(v for v in pw if re.match(r'(g1|g2|g3|lambda|mh2|xdip|pdfY)(_\d+)?$',v)); base=['g1','g2','g3','lambda','mh2']+['xdip','pdfY']*(not ONE); c0=sorted(v for v in pw if v[0]=='C'); trs=sorted(TRW,key=lambda w:(len(w),w))
P=base+[p for p in powers if p not in base]
wrap=lambda xs,ind,sep=', ':(',\n'+ind).join(sep.join(xs[i:i+12]) for i in range(0,len(xs),12))
o[-1]+=wrap(P+['tr_'+w for w in trs]+c0,'        ')+'; } c;'
o.append('    Mat one, '+wrap(sorted('uUdDeE')+long_+[w+'_T' for w in sorted(WT)],'        ')+';')
c2=[k for k in USED if RK[CLS[k[0]]]==2]; c4=[k for k in USED if RK[CLS[k[0]]]==4]; key=lambda k:(ORDER.index(k[0]),k[1])
o.append('    Mat '+wrap([k[0]+'_c'*k[1] for k in sorted(c2,key=key)]+list(MEM_M)+list(MEM_X),'        ')+';')
o.append('    Ten '+wrap([k[0]+'_c'*k[1] for k in sorted(c4,key=key)]+list(MEM_T),'        ')+';'); o.append('    Num '+wrap(list(MEM_N),'        ')+';\n')
b=['void setSM(const double *y%s //'%(')'.ljust(65) if ONE else ', double xdip, double pdfY)'.ljust(65))+' couplings, products of Yukawa matrices and traces','{','    c.g2 = y[0]; c.g1 = y[1]; c.g3 = y[2]; c.lambda = y[3]; c.mh2 = y[4];'+' c.xdip = xdip; c.pdfY = pdfY;'*(not ONE)]
for p in powers:
    if '_' in p: v,q=p.split('_'); q=int(q); b.append('    c.%s = %s;'%(p,'*'.join(['c.'+v]*q)))
b.append('    zero(one); one.v[0] = one.v[8] = one.v[16] = 1.;')
for l,n in zip('ude',('Yu','Yd','Ye')): b.append('    load(%s, y, i%s, false); dagger(%s, %s);'%(l,n,l.upper(),l))
b+=['    setslot<1>(%s, %s, %s);'%(w,w[:-1],w[-1]) for w in long_]
b+=['    transpose(%s_T, %s);'%(w,w) for w in sorted(WT)]+['    c.tr_%s = %s.v[0] + %s.v[8] + %s.v[16];'%(w,w,w,w) for w in trs]+['}']
o.append('\n'.join(b));
b=['void setC(const double *y)                                                                   // coefficients and the products used more than once','{']
b+=['    c.%s = y[layout().C[i%s].comp[0].re];'%(v,v) for v in c0]+['    load(%s, y, i%s, %s);'%(k[0]+'_c'*k[1],k[0],'true' if k[1] else 'false') for k in sorted(c2,key=key)+sorted(c4,key=key)]
for n,v in MEM_M.items():
    if v[0]=='trace': _,s,i,j,w=v; b.append('    trace%s<%d, %d>(%s, %s%s);'%('1' if not w[0] else 'T'*w[1],i,j,n,s,', '+w[0] if w[0] else ''))
b+=['    transpose(%s, %s);'%(n,v[1]) for n,v in MEM_M.items() if v[0]=='T']
b+=['    %s = full%s(%s%s);'%(n,'1' if not w[0] else 'T'*w[1],s,', '+w[0] if w[0] else '') for n,(s,w) in MEM_N.items()]+prodM+prodT+['}']
o.append('\n'.join(b)); o+=FUN
o.append('void betaSM(double *f)\n{\n'+'\n'.join('    %s(f);'%c for c in call_sm if c)+'\n}\nvoid betaSM_dim6(double *f)\n{\n'+'\n'.join('    %s(f);'%c for c in call_6 if c)+'\n}\nvoid betaC(double *f)\n{\n'+'\n'.join('    %s(f);'%c for c in call if c)+'\n}\n};\n')
complete([n for n in ORDER if 'beta_'+n not in call_sm+call]+[n+' (dimension-6 terms)' for n in SMn if has_terms(n,False) and 'beta_'+n+'_dim6' not in call_6],'the formulas')
end='''
// ----------------------------------------------------------------
static Work &work() { static thread_local std::vector<Work> w(1); return w[0]; }           // one per thread
// y, f: arrays with the layout of RGESolver::func; f = two-loop beta functions without the factor 1/(16 pi^2)^2
// smeftInSM: dimension-6 terms in the beta functions of the SM parameters. Other options: see RGESolver::SetNDRParameters
void beta2(const double *y, double *f, double xi_rp, double s_dip, double pdfY, bool smeftInSM)
{
    Work &w = work(); w.setSM(y, s_dip * (xi_rp - 1.), pdfY); w.setC(y); w.betaSM(f); if (smeftInSM) w.betaSM_dim6(f); w.betaC(f);
}
// only the SM parameters (first 59 numbers), without dimension-6 terms
void beta2SM(const double *y, double *f, double pdfY) { Work &w = work(); w.setSM(y, 0., pdfY); w.betaSM(f); }

}
'''
if ONE: end='''
// ----------------------------------------------------------------
static Work &work() { static thread_local std::vector<Work> w(1); return w[0]; }           // one per thread

} // namespace beta1loop

int RGESolver::func(double logmu, const double y[], double f[], void* params)
{
    //the parameter SMEFTinSMbeta governs the inclusion of SMEFT effects in the running of SM parameters.
    const bool SMEFTinSMbeta = *(bool *)params;
    beta1loop::Work &w = beta1loop::work();
    w.setSM(y);
    w.setC(y);
    w.betaSM(f);
    if (SMEFTinSMbeta) w.betaSM_dim6(f);
    w.betaC(f);
    const double loop_factor = 1. / (16. * M_PI * M_PI);
    for (int i = 0; i < NX; i++) f[i] *= loop_factor;
    return GSL_SUCCESS;
}
'''
head='''// BetaFunction.cpp: one-loop beta functions of the SMEFT in the Warsaw basis (RGESolver::func).
// Source: arXiv:2601.19974 (Born, Fuentes-Martin, Thomsen), translated to the Warsaw basis and to the conventions of RGESolver.
// Equal to the formulas of 1308.2627, 1310.4838 and 1312.2014, written by hand in tests/BetaFunctionReference.cpp; tests/OneLoopReference.cpp compares them.
// Numbers instead of symbols, as in the source: NC = 3, Yh = 1/2, Yq = 1/6, Yu = 2/3, Yd = -1/3, Yl = -1/2, Ye = -1; for example (Yq + Yu) g1 = 5/6 g1.
// Written by tools/TwoLoop_NDR/regenerate.sh from the ancillary file of version 2. Do not edit the formulas by hand.
// The sums are sum_a C[.. a ..] M[a, r] or, with x after the name of the matrix M, sum_a M[r, a] C[.. a ..]. In C_tr231, M = 1.
''' if ONE else '''// BetaFunction2Loop_NDR.cpp: two-loop beta functions of the SMEFT in the Warsaw basis, conventions and array layout of RGESolver::func.
// Source: arXiv:2601.19974 (Born, Fuentes-Martin, Thomsen), translated to the Warsaw basis and to the conventions of RGESolver.
// Written by tools/TwoLoop_NDR/regenerate.sh from the ancillary file of version 2. Do not edit the formulas by hand.
// The scheme choices and the open questions about the source are in tools/TwoLoop_NDR/README.md.
'''
h=open(HERE+'/tools.h.in').read().replace('@HEAD@',head).replace('@FACTOR@','16 pi^2' if ONE else '(16 pi^2)^2').replace('@NAMESPACE@','beta1loop' if ONE else 'beta2loop_NDR').replace('@FILE@',FILE)
h=h.replace('@CLASSES@',''.join(str(CLS[n]) for n in ORDER)).replace('@ENUM@',', '.join('i'+n for n in ORDER))
s=h+'// ---------------------------------------------------------------- the beta functions\n'+'\n'.join(o)+end
open(A_.o,'w').write(s); print('%s: %d bytes, %d lines; tensor products %s, matrix products %s; %d beta functions, equal to zero: %s'%(A_.o,len(s),s.count('\n'),BT.info,BM.info,len(ORDER),', '.join(ZERO) or 'none'))
