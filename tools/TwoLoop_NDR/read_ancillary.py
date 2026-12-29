"""SMEFT_Beta_Functions.m (ancillary file of arXiv:2601.19974v2) -> polynomials in the paper's conventions, {name: {1: ..., 2: ...}} (powers of 1/(16 pi^2)).
The ten entries that hold the beta function of the conjugate coupling are conjugated. Weinberg operator and theta terms are left out."""
import sys,os,re,hashlib
from algebra import *
from names import rank
FILE=os.environ.get('ANCILLARY','SMEFT_Beta_Functions.m')
SHA256='638d0aea8aff3d8e11bd15e67f41cc896ba647652e41da56f86fe1b8391581a5'
# ---- parser: value = list of terms (coefficient, [factor]); factor = (name, power) or (name, indices); '~' = complex conjugate
def split0(b,sep=','):
    """split at depth 0, ignoring strings"""
    out=[];d=0;s=0;k=0;n=len(b);ins=False
    while k<n:
        c=b[k]
        if ins:
            if c=='\\': k+=2; continue
            if c=='"': ins=False
        elif c=='"': ins=True
        elif c in '([{': d+=1
        elif c in ')]}': d-=1
        elif c==sep and d==0: out.append(b[s:k]); s=k+1
        k+=1
    out.append(b[s:]); return out
def pmul(a,b): return [(x*y,f+g) for x,f in a for y,g in b]
def parse_m():
    data=open(FILE,'rb').read()
    if hashlib.sha256(data).hexdigest()!=SHA256: sys.exit('%s is not the file of version 2 of arXiv:2601.19974 (SHA-256 %s)'%(FILE,SHA256))
    t=data.decode()
    t=t.replace('\\[Mu]','mu').replace('\\[Lambda]','lam').replace('\\[Theta]','theta')
    b=t[t.index('<|')+2:t.rindex('|>')]
    toks=re.compile(r'\s*(\d+|[A-Za-z][\w$]*|.)',re.S)
    R={}
    for p in split0(b):
        k,v=p.split('->',1); R[k.strip()]=P(toks.findall(v)).expr()
    return R
class P:
    def __init__(s,t): s.t=[x for x in t if x.strip()]; s.i=0
    def pk(s): return s.t[s.i] if s.i<len(s.t) else ''
    def nx(s): s.i+=1; return s.t[s.i-1]
    def ex(s,c):
        a=s.nx(); assert a==c,(a,c,s.t[s.i-8:s.i+8])
    def expr(s):
        r=[];sg=1
        if s.pk() in '+-' and s.pk(): sg=-1 if s.nx()=='-' else 1
        r+=pmul([(Fr(sg),[])],s.term())
        while s.pk() and s.pk() in '+-':
            sg=-1 if s.nx()=='-' else 1; r+=pmul([(Fr(sg),[])],s.term())
        return r
    def term(s):
        r=s.fac()
        while s.pk() and s.pk() in '*/':
            o=s.nx(); f=s.fac()
            if o=='/': (c,x),=f; assert not x; f=[(1/c,[])]
            r=pmul(r,f)
        return r
    def fac(s):
        r=s.atom()
        if s.pk()=='^':
            s.nx(); n=int(s.nx()); q=r
            if len(r)==1 and len(r[0][1])==1 and isinstance(r[0][1][0][1],int): return [(r[0][0]**n,[(r[0][1][0][0],r[0][1][0][1]*n)])]
            for _ in range(n-1): q=pmul(q,r)
            r=q
        return r
    def idx(s):
        s.ex('Index');s.ex('[');n=s.nx()
        while s.pk()!=',': n+=s.nx()
        s.ex(',');s.ex('Flavor');s.ex(']'); return n.replace('$','')
    def atom(s):
        a=s.nx()
        if a.isdigit(): return [(Fr(int(a)),[])]
        if a=='(' : r=s.expr(); s.ex(')'); return r
        if a=='-': return pmul([(Fr(-1),[])],s.fac())
        if a=='hbar': return [(Fr(1),[('hbar',1)])]
        if a=='I': return [(Fr(1),[('I',1)])]
        if a=='Delta':
            s.ex('[');i=s.idx();s.ex(',');j=s.idx();s.ex(']'); return [(Fr(1),[('delta',(i,j))])]
        if a=='Bar':
            s.ex('[');r=s.atom();s.ex(']')
            return [(c,[(n+'~',i) for n,i in f]) for c,f in r]
        assert a=='Coupling',(a,s.t[s.i-10:s.i+10])
        s.ex('[');n=s.nx();s.ex(',');s.ex('{');ix=[]
        while s.pk()!='}':
            if s.pk()==',': s.nx()
            ix.append(s.idx())
        s.ex('}');s.ex(',');s.nx();s.ex(']')
        return [(Fr(1),[(n,tuple(ix) if ix else 1)])]
# ---- entries of the file
CONJ={'Yu','cuH','cuB','cuW','cuG','cledq','cquqd1','cquqd2','clequ','cluqe'}
# CP-odd terms i mu2 g^n C Y of the two-loop Yukawa beta functions: value in the ancillary PDF, Eqs. (2.6), (2.8), (2.10), minus value in the .m file.
# They enter multiplied by the symbol 'pdfY': 0 = .m (= .cdf), 1 = PDF. Open question for the authors.
CPODD={'cHBt':({'gY':4},{'Ye':(Fr(75,4),Fr(45,2)),'Yu':(Fr(199,36),Fr(125,18)),'Yd':(-Fr(5,36),Fr(5,18))}),
       'cHWt':({'gL':4},{y:(Fr(21,4),Fr(15,2)) for y in YUK}),
       'cHWtB':({'gL':2,'gY':2},{'Ye':(-Fr(81,8),-Fr(45,4)),'Yu':(-Fr(47,8),-Fr(25,4)),'Yd':(-Fr(13,8),-Fr(5,4))}),
       'cWt':({'gL':6},{y:(Fr(5,4),Fr(0)) for y in YUK}),
       'cHGt':({'gs':4},{y:(Fr(136,3),Fr(160,3)) for y in ('Yu','Yd')}),
       'cGt':({'gs':6},{y:(-Fr(112,3),-Fr(24)) for y in ('Yu','Yd')})}
def add_cpodd(out):
    for c,(g,v) in CPODD.items():
        for y,(pdf,m) in v.items():
            s={**g,c:1,'mu2':1,'I':1}; T=(y,0,('d1','d2'))
            now=sum(a for a,q,t in out[y][2] if q==s and len(t)==1 and t[0][:2]==T[:2])
            assert now==m,(c,y,now,m)              # the .m value listed above must be the one in the file
            out[y][2].append((pdf-m,{**s,'pdfY':1},(T,)))
def RANK(r): return 0 if r in ('gY2','gL2','gs2','lam','mu2') else rank(r)
def paper():
    out={}; info={'Weinberg terms left out':0,'terms with two dimension-6 coefficients left out':0}
    for r,p in parse_m().items():
        if r.startswith('theta') or r=='cllHH': continue
        o={1:[],2:[]}
        for c,f in p:
            s={};t=[];h=0;w=0
            for n,i in f:
                b=n.endswith('~'); n=n.rstrip('~')
                if n=='hbar': h+=i
                elif n=='cllHH': w=1
                elif isinstance(i,int): s[n]=s.get(n,0)+i
                else: t.append((n,int(b),tuple(i)))
            if w: info['Weinberg terms left out']+=1; continue
            m=mul([(Fr(1),{},())],[(Fr(c),s,tuple(t))])
            m=rename(m,{'d%d'%(k+1):'d%d'%(k+1) for k in range(RANK(r))})        # the file also calls the summed indices d1, d2, ...
            if not m: info['terms with two dimension-6 coefficients left out']+=1
            o[h]+=conj(m) if r in CONJ else m
        out[r]=o
    add_cpodd(out)
    return out,info
