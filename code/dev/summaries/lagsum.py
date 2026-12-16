import pandas as pd, numpy as np, os
R='/home/claude/clif_workspace/clif-pbwpfvc/results'
beta={'null':0,'small':0.05,'large':0.15,'confnull':0}
rows=[]
for r in range(20):
    for w in beta:
        site=f'synthetic_core_{w}'+('' if r==0 else f'_r{r}')
        d=pd.read_csv(f'{R}/{site}/surrogate/injury_lag_{site}.csv',keep_default_na=False,na_values=['NA',''])
        d=d[(d.term=='lambda')&(d.adjustment=='none')]
        d=d.assign(r=r,world=w,planted=10*beta[w]); rows.append(d)
d=pd.concat(rows)
d['cov']=(d.est-1.96*d.se<=d.planted)&(d.est+1.96*d.se>=d.planted)
d['rej']=(d.est-1.96*d.se>0)|(d.est+1.96*d.se<0)
def s(x):
    n=x.est.notna().sum(); es=x.est.std(); c=x['cov'].mean(); rj=x.rej.mean()
    return pd.Series(dict(n=n,mean=x.est.mean(),bias=x.est.mean()-x.planted.iloc[0],mcse=es/np.sqrt(n),empSE=es,modSE=x.se.mean(),
       cov=100*c,rej=100*rj,npat=x.n_patients.median(),nrow=x.n.median()))
pd.set_option('display.width',250)
out=d.groupby(['marker','lag','model','world'],sort=False).apply(s).round(3)
print(out.to_string())
