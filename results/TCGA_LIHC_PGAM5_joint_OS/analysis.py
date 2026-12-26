import pandas as pd,numpy as np
from itertools import combinations
from scipy.stats import spearmanr,false_discovery_control,chi2
from lifelines import KaplanMeierFitter,CoxPHFitter
from lifelines.statistics import logrank_test,multivariate_logrank_test,proportional_hazard_test
x=pd.read_csv('input_CPM.csv',index_col=0)
d=x.iloc[:,:7].copy()
core='MKI67 TOP2A UBE2C BIRC5 CENPF NUSAP1 TK1 TYMS CDC20 CCNB1 CCNB2 CDK1 AURKB'.split()
g=pd.read_csv('M1.csv').gene
wide=list(g[g.isin(x.columns)])
assert set(core)<=set(wide) and 'PGAM5' not in wide and len(wide)==133
def z(x):return (x-x.mean())/x.std()
a=np.log2(x[wide]+1)
pd.DataFrame(dict(core=a.columns.isin(core),mean=a.mean(),sd=a.std())).to_csv('scaling.csv')
d['PGAM5']=x.PGAM5;d['P']=z(np.log2(1+x.PGAM5));d['p_hi']=(d.PGAM5>d.PGAM5.median()).astype(int)
d['male']=d.sex.map({'male':1,'female':0})
st=d.stage.str.extract('Stage (IV|III|II|I)',expand=False)
d['II']=st.eq('II').astype(float).where(st.notna());d['III_IV']=st.isin(['III','IV']).astype(float).where(st.notna())
adj=['age','male','II','III_IV']
groups=['LL','LH','HL','HH']
rows=[];pair=[];co=[];stats=[];rng=np.random.default_rng(206)
def rmst(t,e):
 o=t.argsort();t=t[o];e=e[o]
 times,c=np.unique(t,return_index=True)
 S=np.cumprod(1-np.add.reduceat(e,c)/(len(t)-c))
 return np.diff(np.minimum(np.r_[0,times,60],60))@np.r_[1,S]
for panel,genes in [('core',core),('wide',wide)]:
 score=z(a[genes]).mean(axis=1);d[panel]=score
 d['S']=z(score);d['s_hi']=(score>score.median()).astype(int)
 group=np.where(d.s_hi,'H','L').astype('U2')
 group=np.char.add(group,np.where(d.p_hi,'H','L'))
 d[panel+'_group']=group
 for k in groups[1:]:d[k]=(group==k).astype(int)
 d['binary_int']=d.s_hi*d.p_hi;d['continuous_int']=d.S*d.P
 rho,p=spearmanr(score,d.PGAM5)
 lr=multivariate_logrank_test(d.days,group,d.event)
 boot={};point={}
 for k in groups:
  u=d[group==k];t=u.days.values/30.4375;e=u.event.values
  km=KaplanMeierFitter().fit(t,e)
  point[k]=rmst(t,e)
  boot[k]=np.array([rmst(t[i],e[i]) for i in rng.integers(len(t),size=(3000,len(t)))])
  rows.append([panel,k,len(t),int(e.sum()),km.median_survival_time_,*km.predict([12,36,60]),point[k],*[(t>=i).sum() for i in range(0,61,12)]])
 pv=[]
 for l,h in combinations(groups,2):
  u=d[group==l];v=d[group==h]
  pv.append(logrank_test(u.days,v.days,u.event,v.event).p_value)
 for (l,h),pval,q in zip(combinations(groups,2),pv,false_discovery_control(pv)):
  pair.append([panel,l,h,pval,q,point[h]-point[l],*np.quantile(boot[h]-boot[l],[.025,.975])])
 for name,cols in [('group',groups[1:]),('binary',['s_hi','p_hi','binary_int']),('continuous',['S','P','continuous_int']),('additive',['S','P'])]:
  for adjust in [False,True]:
   v=d[['days','event']+cols+(adj if adjust else [])].dropna()
   c=CoxPHFitter().fit(v,'days','event')
   ph=proportional_hazard_test(c,v,time_transform='rank').summary.p
   for key,s in c.summary.iterrows():
    co.append([panel,name,adjust,len(v),int(v.event.sum()),key,s['exp(coef)'],s['exp(coef) lower 95%'],s['exp(coef) upper 95%'],s.p,ph[key]])
   if name=='group' and adjust:
    null=CoxPHFitter().fit(v[['days','event']+adj],'days','event')
    overall=chi2.sf(2*(c.log_likelihood_-null.log_likelihood_),3)
 stats.append([panel,len(genes),score.median(),d.PGAM5.median(),rho,p,lr.test_statistic,lr.p_value,overall])
d.iloc[:,:11].join(d[['core','core_group','wide','wide_group']]).to_csv('patients.csv')
for name,r,head in [('KM',rows,'panel group n deaths median_m OS1 OS3 OS5 RMST60 risk0 risk12 risk24 risk36 risk48 risk60'),('pairwise',pair,'panel ref test p BH_q diff_RMST60 lo hi'),('cox',co,'panel model adjusted n events term HR lo hi p PH_p'),('overall',stats,'panel genes score_cut PGAM5_CPM_cut rho rho_p chi2 logrank_p adjusted_LRT_p')]:
 pd.DataFrame(r,columns=head.split()).to_csv(name+'.csv',index=False)
res=[]
for period,early in [('0-12',True),('12+',False)]:
 v=d[['days','event','core_group']+adj].dropna().copy()
 for k in groups[1:]:v[k]=(v.core_group==k).astype(int)
 v=v.drop(columns='core_group')
 if early:
  v.event*=v.days<=365.25;v.days=v.days.clip(upper=365.25)
 else:
  v=v[v.days>365.25].copy();v.days-=365.25
 c=CoxPHFitter().fit(v,'days','event')
 for k in groups[1:]:
  s=c.summary.loc[k]
  res.append([period,len(v),v.event.sum(),k,s['exp(coef)'],s['exp(coef) lower 95%'],s['exp(coef) upper 95%'],s.p])
pd.DataFrame(res,columns='months n deaths group HR lo hi p'.split()).to_csv('period.csv',index=False)
