import glob, numpy as np
from scipy import stats
print('%-7s %2s %4s %10s %8s %8s %6s %10s'%('arm','P','n','days','sd','diff%','Welch p','conserved'))
ref=None
for arm in ('mrg','philox'):
    for P in (1,2,4,8):
        d=[];ok=0;n=0
        for f in glob.glob(f'eqp/{arm}/P{P}/rep*/run_summary.dat'):
            w=open(f).read().split(); d.append(float(w[7])); n+=1
            s=open(f.replace('run_summary.dat','stdout.txt')).read()
            ok+= ('Crossers into occupied sites =            0' in s)
        d=np.array(d)
        if ref is None: ref=d
        p=stats.ttest_ind(d,ref,equal_var=False).pvalue if d is not ref else float('nan')
        print('%-7s %2d %4d %10.4f %8.4f %8.2f %6.2f %7d/%d'%(arm,P,n,d.mean(),d.std(ddof=1),100*(d.mean()/ref.mean()-1),p,ok,n))
