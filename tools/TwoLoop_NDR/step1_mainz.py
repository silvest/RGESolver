"""Step 1: two-loop RGEs in the Mainz basis with RGESolver's conventions.
Mainz operators have the same form as in the paper, but written with D = d + i g A, eps_{0123}=+1, Y = Y_paper^+, lambda = lambda_paper/2, mh2 = 2 mu^2."""
import pickle
from algebra import *
from names import *
from read_ancillary import paper
SIGN={n:-1 for n in ['cG','cW','cHBt','cHWt','cHGt','cHWtB','cuG','cuW','cuB','cdG','cdW','cdB','ceW','ceB']}   # c_paper = -c
def convert():
    B,info=paper()
    sr={'gY':sc(g1=1),'gL':sc(g2=1),'gs':sc(g3=1),'lam':scale(sc(**{'lambda':1}),2),'mu2':scale(sc(mh2=1),Fr(1,2))}
    tr={y:ten(y,'d2','d1',conj=1) for y in YUK}
    for n,s in SIGN.items():
        if rank(n): tr[n]=scale(ten(n,'d1','d2'),-1)
        else: sr[n]=scale(sc(**{n:1}),-1)
    O={}
    for r in SM+MAINZ: O[r]={}
    for h in (1,2):
        b={r:subst(p[h],tr,sr) for r,p in B.items()}
        for new_,old in (('g1','gY2'),('g2','gL2'),('g3','gs2')): O[new_][h]=collect(mul(b[old],[(Fr(1,2),{new_:-1},())]))
        O['lambda'][h]=collect(scale(b['lam'],Fr(1,2))); O['mh2'][h]=collect(scale(b['mu2'],2))
        for y in YUK: O[y][h]=collect(conj(at(b[y],'d2','d1')))
        for n in MAINZ: O[n][h]=collect(scale(b[n],SIGN.get(n,1)))
    return O,info
if __name__=='__main__':
    O,info=convert(); pickle.dump(O,open('mainz.pkl','wb')); print(info)
    assert sum('pdfY' in t[1] for y in YUK for t in O[y][2])==16
    print('Mainz basis, RGESolver conventions: terms at one loop',sum(len(p[1]) for p in O.values()),', at two loops',sum(len(p[2]) for p in O.values()))
