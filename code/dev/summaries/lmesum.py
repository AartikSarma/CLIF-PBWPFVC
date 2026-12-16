import glob, re, pandas as pd, numpy as np
R='/home/claude/clif_workspace/clif-pbwpfvc/results'
rows=[]
for f in glob.glob(R+'/synthetic_core_*/injury/jm_estimates_*lmeonly_7d_*.csv'):
    d=pd.read_csv(f,keep_default_na=False,na_values=['NA'])
    d=d[d.term=='log_pfvc_sd:vent_day']
    m=re.search(r'synthetic_core_(null|small|large)(?:_r(\d+))?/',f)
    for _,x in d.iterrows():
        sgn=1 if x.marker=='platelets' else -1
        rows.append(dict(world=m.group(1),draw=int(m.group(2) or 0),marker=x.marker,adj=x.adjustment,
                         est=sgn*x.estimate,se=x.sd,lo=min(sgn*x.lo,sgn*x.hi),hi=max(sgn*x.lo,sgn*x.hi),
                         npat=x.n_patients,deaths=x.n_deaths))
d=pd.DataFrame(rows)
truth={'null':0,'small':0.0059,'large':0.0176}
d['truth']=d.world.map(truth)
d['cov']=(d.lo<=d.truth)&(d.truth<=d.hi); d['rej']=(d.lo>0)|(d.hi<0)
d.to_csv('/tmp/lme_draws.csv',index=False)
g=d.groupby(['marker','adj','world'])
s=g.agg(n=('est','size'),mean=('est','mean'),empSE=('est','std'),modSE=('se','mean'),cov=('cov','mean'),rej=('rej','mean'),npat_lo=('npat','min'),npat_hi=('npat','max'))
s['bias']=s['mean']-s.index.get_level_values('world').map(truth)
s['mcse_b']=s.empSE/np.sqrt(s.n)
for c in ['cov','rej']: s[c]=100*s[c]
pd.set_option('display.width',200); print(s.round(4))
