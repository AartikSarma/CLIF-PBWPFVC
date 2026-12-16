import pandas as pd, numpy as np
d=pd.read_csv('/tmp/death_redraw.csv',keep_default_na=False,na_values=['NA'],dtype={'analysis':str})
g=d[d.analysis=='04'].copy()
g['cov']=((g.est-1.96*g.se<=g.truth)&(g.est+1.96*g.se>=g.truth))
g['rej']=((g.est-1.96*g.se>0)|(g.est+1.96*g.se<0))
def summ(x):
    n=len(x); b=x.est.mean()-x.truth.iloc[0]; es=x.est.std(); c=x['cov'].mean(); r=x.rej.mean()
    return pd.Series(dict(n=n,mean=x.est.mean(),bias=b,mcse_b=es/np.sqrt(n),empSE=es,modSE=x.se.mean(),cov=100*c,mcse_c=100*np.sqrt(c*(1-c)/n),rej=100*r,mcse_r=100*np.sqrt(r*(1-r)/n),
      b_vt=x.b_vt.mean(), b_pbw=x.b_pbw.mean()))
pd.set_option('display.width',250)
print(g.groupby(['scale','world','spec']).apply(summ).round(3).to_string())
a=d[d.analysis=='03']
print(a.groupby(['scale','world','spec']).est.agg(n='count',mean='mean',sd='std',lt2=lambda x:100*(x<-2).mean(),gt2=lambda x:100*(x>2).mean()).round(1).to_string())
print(d[d.analysis=='04'].groupby(['scale','world']).agg(deaths=('deaths','mean'),n=('n','mean')).round(0))
