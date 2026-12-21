# CA-level equivalence of generators: TOST on means (margin +-1 % of the MRG mean) and two-sample KS
import numpy as np, glob, sys
from scipy import stats
def load(g):
    rows=[]
    for f in sorted(glob.glob(f'eq/{g}/*/res.txt')):
        w=open(f).read().split(); rows.append([float(w[i]) for i in (1,3,5,7)])
    return np.array(rows)
D={g:load(g) for g in ('mrg','philox','mlcg')}
names=['t50','t90','t99','t99.9']; ref=D['mrg']
print('n =', {g:len(v) for g,v in D.items()})
print('%-8s %-6s %9s %9s %8s %10s %8s'%('gen','meas','mean (d)','sd (d)','diff %','TOST p','KS p'))
for g in ('mrg','philox','mlcg'):
    for j,n in enumerate(names):
        a,b=D[g][:,j],ref[:,j]; m=b.mean(); d=a.mean()-m; se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b)); df=len(a)+len(b)-2
        delta=0.01*m
        p=max(stats.t.sf((d+delta)/se,df), stats.t.cdf((d-delta)/se,df)) if se>0 else 0.0
        ks=stats.ks_2samp(a,b).pvalue if g!='mrg' else float('nan')
        print('%-8s %-6s %9.4f %9.4f %8.2f %10.2g %8.2f'%(g,n,a.mean(),a.std(ddof=1),100*d/m,p if g!='mrg' else float('nan'),ks))
