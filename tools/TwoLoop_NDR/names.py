"""Names and flavour symmetries. Mainz coefficients keep the names of the ancillary file (1 = parallel, 2 = cross contraction,
t = dual field strength); Warsaw coefficients and SM couplings have the names of RGESolver."""
import algebra as A
W0=['CG','CGtilde','CHB','CHBtilde','CHG','CHGtilde','CHW','CHWtilde','CHWB','CHWtildeB','CW','CWtilde','CHbox','CHD','CH']
W2H=['CHl1','CHl3','CHe','CHq1','CHq3','CHu','CHd']
W2=['CuH','CdH','CeH','CuG','CuW','CuB','CdG','CdW','CdB','CeW','CeB','CHud']
W4S=['Cll','Cqq1','Cqq3','Cee','Cuu','Cdd']
W4H=['Clq1','Clq3','Ceu','Ced','Cud1','Cud8','Cle','Clu','Cld','Cqe','Cqu1','Cqu8','Cqd1','Cqd8']
W4=['Cledq','Cquqd1','Cquqd8','Clequ1','Clequ3']
WARSAW=W0+W2H+W2+W4S+W4H+W4
M0=['cG','cGt','cHB','cHBt','cHG','cHGt','cHW','cHWt','cHWB','cHWtB','cW','cWt','cHD1','cHD2','cH']
M2H=['cHl1','cHl2','cHe','cHq1','cHq2','cHu','cHd']
M2=['cuH','cdH','ceH','cuG','cuW','cuB','cdG','cdW','cdB','ceW','ceB','cHud']
M4S=['cll','cqq1','cqq2','cee','cuu','cdd']
M4H=['clq1','clq2','ceu','ced','cud1','cud2','cle','clu','cld','cqe','cqu1','cqu2','cqd1','cqd2']
M4=['cledq','cquqd1','cquqd2','clequ','cluqe']
MAINZ=M0+M2H+M2+M4S+M4H+M4
SM0=['g1','g2','g3','lambda','mh2']; SM=SM0+['Yu','Yd','Ye']
A.HERM2.update(W2H+M2H); A.HERM4.update(W4S+W4H+M4S+M4H); A.SYM4.update(W4S+M4S); A.FIERZ.update(['Cee','cee'])
def rank(n): return 0 if n in SM0+W0+M0 else 2 if n in ['Yu','Yd','Ye']+W2H+W2+M2H+M2 else 4
