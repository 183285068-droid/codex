import numpy as np,pandas as pd
from scipy.stats import hypergeom,false_discovery_control
panel='CD163 CD36 CD44 CD47 CD74 CD80 CD86 CD40 CD38 CD33 CD22 CD19 CD14 CD68 CD63 CD52 CD70 CD81 CD9 CD84 CD93 CD96 CD97 CD99 CD151 CD180 CD200R1 CD274 CD276 CD300A CD300E CD302 CD320 CSF1R TREM2 TREM1 MERTK AXL MRC1 MARCO MSR1 FOLR2 FCGR1A FCGR2A FCGR2B FCGR3A LILRB1 LILRB2 LILRB4 LILRB5 HAVCR2 SIRPA SIRPB1 ITGAM ITGAX ITGB2 ITGA4 ITGA5 ITGAV ITGB1 ICAM1 VCAM1 CCR2 CCR5 CXCR4 CX3CR1 CLEC5A CLEC10A CLEC4E TFRC SLC3A2 SLC7A5 SLC2A1 CD1D IL17RA IL10RA IL6R IL6ST TNFRSF1A TNFRSF1B TNFRSF11A ENTPD1 NT5E SIGLEC1 SIGLEC7 SIGLEC9 SIGLEC10 SIGLEC12 PDCD1LG2 PVR NECTIN2 SPN ADAM17 PLAUR GPNMB LAIR1 VSIR OLR1 LDLR LRP1 LAMP1 LAMP2 SLC40A1 SCARB1 STAB1 TIMD4 DPP4 SDC1 MS4A4A MS4A6A MS4A7'.split()
surf=set(open('surface.txt').read().split())|set(panel)
def read(k):
 u=pd.read_csv(k+'_input.csv.gz',index_col=0)
 assert set(u.columns[3:])<=surf
 return u,pd.read_csv(k+'_DE.csv',index_col=0)
def stat(u):
 genes=u.columns[3:];p=u.PGAM5_counts.values>0;A=u.iloc[:,3:].values>0
 z=A[p].sum(0);w=A[~p].sum(0)
 tab=pd.DataFrame(dict(yes=z,no=w,delta=z/p.sum()-w/(~p).sum()),index=genes)
 strata=u.groupby('patient_id').total_counts.transform(lambda s: (s.rank(pct=True)>.5).astype(int))
 for method,keys in [('donor',[u.patient_id]),('depth',[u.patient_id,strata])]:
  groups=list(u.groupby(keys).indices.values())
  exp=np.zeros(len(genes));dist=np.zeros((p.sum()+1,len(genes)));dist[0]=1
  for i in groups:
   n=p[i].sum()
   if n==0:continue
   K=A[i].sum(0);exp+=K*n/len(i)
   prob=hypergeom.pmf(np.arange(n+1)[:,None],len(i),K,n)
   nxt=np.zeros_like(dist)
   for r in range(n+1):nxt[r:]+=dist[:len(dist)-r]*prob[r]
   dist=nxt
  tab[method+'_excess']=z-exp
  tab[method+'_p']=np.minimum(1,2*np.minimum((dist*(np.arange(len(dist))[:,None]>=z)).sum(0),(dist*(np.arange(len(dist))[:,None]<=z)).sum(0)))
 return tab
a,b=[read(k) for k in ['M1','M8']]
common=sorted(set(a[0].columns[3:])&set(b[0].columns[3:]))
common=[g for g in common if all((u[g]>0).sum()>=10 for u,de in [a,b])]
def run(k,pair):
 u,de=pair;t=stat(u[list(u.columns[:3])+common])
 for c in ['depth','donor']:t[c+'_q']=false_discovery_control(t[c+'_p'])
 return t.join(de[['log2FC','BH_q','DEG']]).add_prefix(k+'_')
res=run('M1',a).join(run('M8',b))
res.index.name='gene'
r=res.copy()
print(len(res))
dist=np.ones((1,len(r)));obs=np.zeros(len(r))
for k in ['M1','M8']:
 d=pd.read_csv(k+'_input.csv.gz');p=(d.PGAM5_counts>0)
 dep=d.groupby('patient_id').total_counts.rank(pct=True)>.5
 for i in d.groupby(['patient_id',dep]).indices.values():
  n=p.iloc[i].sum()
  if n==0:continue
  A=d.iloc[i][r.index].values>0
  obs+=A[p.iloc[i].values].sum(0)
  prob=hypergeom.pmf(np.arange(n+1)[:,None],len(i),A.sum(0),n)
  nxt=np.zeros((len(dist)+n,len(r)))
  for j in range(n+1):nxt[j:j+len(dist)]+=dist*prob[j]
  dist=nxt
 for col,den in [('yes',p.sum()),('no',(~p).sum())]:r[k+'_'+col+'_pct']=100*r[k+'_'+col]/den
assert np.allclose(dist.sum(0),1)
idx=np.arange(len(dist))[:,None]
r['combined_p']=np.minimum(1,2*np.minimum((dist*(idx>=obs)).sum(0),(dist*(idx<=obs)).sum(0)))
r['combined_q']=false_discovery_control(r.combined_p)
r.sort_values('combined_p').to_csv('recomputed.csv',encoding='utf-8-sig')
print(r.nsmallest(8,'combined_p')[['combined_p','combined_q']]);print(r.loc[['CD40','ALCAM','CD47','TREM2','FCGR1A'],['combined_p','combined_q']])

pd.testing.assert_frame_equal(pd.read_csv('results.csv'),pd.read_csv('recomputed.csv'),rtol=1e-10,atol=1e-14)
print('Verified all result columns.')
