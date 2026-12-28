from pathlib import Path
here = Path(__file__).resolve().parent
import pandas as pd,numpy as np
from scipy.stats import hypergeom,fisher_exact,false_discovery_control
r=pd.read_csv(here.parent / 'results.csv',index_col=0)
assert len(r)==322
dist=np.ones((1,len(r)));frames=[]
for k in ['M1','M8','pool']:
 if k!='pool':
  d=pd.read_csv(here.parent / (k+'_input.csv.gz'));frames.append(d)
 else:d=pd.concat(frames,ignore_index=True)
 z=d.PGAM5_counts>0
 print(k,d.groupby(z).total_counts.agg(['size','median']))
 a=d[r.index].gt(0)
 y=a[z].sum();n=a[~z].sum()
 if k!='pool':
  assert (y==r[k+'_yes']).all() and (n==r[k+'_no']).all()
  f=hypergeom.pmf(np.arange(z.sum()+1)[:,None],len(d),(y+n).values,z.sum())
  dist=np.array([np.convolve(x,b) for x,b in zip(f.T,dist.T)]).T
 r[k+'_OR'],r[k+'_Fisher_p']=np.array([fisher_exact([[i,z.sum()-i],[j,(~z).sum()-j]]) for i,j in zip(y,n)]).T
 r[k+'_Fisher_q']=false_discovery_control(r[k+'_Fisher_p'])
 if k=='pool':
  r['positive_pct']=100*y/z.sum();r['negative_pct']=100*n/(~z).sum()
  distpool=hypergeom.pmf(np.arange(z.sum()+1)[:,None],len(d),(y+n).values,z.sum())
for key,f in [('cohort',dist),('pool_equal_tail',distpool)]:
 assert np.allclose(f.sum(0),1)
 idx=np.arange(len(f))[:,None]
 r[key+'_p']=np.minimum(1,2*np.minimum((f*(idx>=y.values)).sum(0),(f*(idx<=y.values)).sum(0)))
 r[key+'_q']=false_discovery_control(r[key+'_p'])
for key in ['combined','cohort','pool_equal_tail','pool_Fisher','M1_Fisher','M8_Fisher']:
 print(key,(r[key+'_p']<.05).sum(),(r[key+'_q']<.05).sum(),r[key+'_q'].min())
r.sort_values('pool_Fisher_p').to_csv(here / 'unstratified.csv',encoding='utf-8-sig')
print(r.loc[r.nsmallest(10,'pool_Fisher_p').index.union(['CD81','ALCAM','CD40','ENTPD1','CD47','CD46','ADAM9','ACVRL1']),['positive_pct','negative_pct','pool_OR','pool_Fisher_p','pool_Fisher_q','cohort_p','cohort_q','combined_p']].sort_values('pool_Fisher_p').round(5).to_string())
