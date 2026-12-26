import pandas as pd,numpy as np
from lifelines import KaplanMeierFitter,CoxPHFitter
from lifelines.statistics import logrank_test,proportional_hazard_test
d=pd.read_csv('patients.csv',index_col=0)
d['male']=d.sex.map({'male':1,'female':0})
d['stage_group']=d.stage.str.extract(r'Stage (IV|III|II|I)',expand=False).replace({'IV':'III'})
d['s2']=d.stage_group.eq('II').astype(float).where(d.stage_group.notna())
d['s34']=d.stage_group.eq('III').astype(float).where(d.stage_group.notna())
d['OS_group']=np.where(d.proxy.isna(),'missing',np.where(d.proxy>d.proxy.median(),'higher','lower'))
d.to_csv('survival_groups.csv')
rows=[];km=[]
for k in ['proxy','high','pos_proxy','mix0.45','mix0.8','bulk_PGAM5_CPM']:
 t=d.dropna(subset=[k]).copy();cut=t[k].median();t['x']=(t[k]>cut).astype(int)
 l=t[t.x==0];h=t[t.x==1]
 p=logrank_test(l.days,h.days,l.event,h.event).p_value
 for i,u in enumerate([l,h]):
  model=KaplanMeierFitter().fit(u.days,u.event)
  km.append([k,cut,i,len(u),u.event.sum(),model.median_survival_time_/30.4375,*model.predict(np.array([1,3,5])*365.25),p])
 for cont in [False,True]:
  if cont:t['x']=(t[k]-t[k].mean())/t[k].std()
  for adj in [False,True]:
   a=t[['x','days','event']+(['age','male','s2','s34'] if adj else [])].dropna()
   c=CoxPHFitter().fit(a,'days','event')
   s=c.summary.loc['x']
   rows.append([k,cont,adj,len(a),a.event.sum(),s['exp(coef)'],s['exp(coef) lower 95%'],s['exp(coef) upper 95%'],s.p,proportional_hazard_test(c,a,time_transform='rank').summary.loc['x','p']])
pd.DataFrame(km,columns='indicator threshold higher n events median_months OS1 OS3 OS5 logrank_p'.split()).to_csv('KM.csv',index=False)
pd.DataFrame(rows,columns='indicator perSD adjusted n events HR lower upper p PH_p'.split()).to_csv('Cox.csv',index=False)
