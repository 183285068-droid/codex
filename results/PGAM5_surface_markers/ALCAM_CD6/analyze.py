import pandas as pd,numpy as np
from scipy.stats import spearmanr,fisher_exact,rankdata,wilcoxon
from scipy.stats.contingency import odds_ratio
from itertools import permutations
def expr(u,g):return np.log2(1+1e6*u[g].sum()/u.total_counts.sum()) if len(u) else np.nan
def pct(u,g):return 100*(u[g]>0).mean()
a=[];ms=[];co=[]
old=pd.read_csv('../unstratified/unstratified.csv',index_col=0).loc['ALCAM']
for k,name in [('1','GSE149614'),('8','GSE202642')]:
 m=pd.read_csv('../M'+k+'_input.csv.gz',index_col=0)[['patient_id','total_counts','PGAM5_counts','ALCAM']].copy()
 m['cohort']=name;m['P']=m.PGAM5_counts>0;m['A']=m.ALCAM>0
 m['logA']=np.log1p(1e4*m.ALCAM/m.total_counts)
 m['logP']=np.log1p(1e4*m.PGAM5_counts/m.total_counts)
 ms.append(m)
 t=pd.read_csv('T'+k+'.csv.gz',index_col=0)
 assert set(m.patient_id)==set(t.patient_id)
 for p,u in m.groupby('patient_id'):
  v=t[t.patient_id==p];w=v[v[['CD3D','CD3E','TRAC']].sum(axis=1)>0]
  y=u[u.P];n=u[~u.P]
  a.append([name,p,len(u),len(v),len(y),u.A.sum(),y.A.sum(),(v.CD6>0).sum(),expr(u,'ALCAM'),expr(v,'CD6'),pct(u,'ALCAM'),pct(v,'CD6'),pct(y,'ALCAM'),pct(n,'ALCAM'),y.logA.mean(),n.logA.mean(),len(w),expr(w,'CD6'),100*(u.P&u.A).mean()])
d=pd.DataFrame(a,columns='cohort patient M T P A PA CD6pos A_expr CD6_expr A_pct CD6_pct A_in_P A_in_neg meanA_P meanA_neg T_confirmed CD6_confirmed double_pct'.split())
d['main']=(d.M>=5)&(d['T']>=30);d.to_csv('matched.csv',index=False)
print(d.iloc[:,:12].round(2).to_string(index=False));print(d.groupby('cohort')[['T','CD6pos']].sum())
for k,m in zip(['M1','M8','pool'],ms+[pd.concat(ms)]):
 y=m[m.P];n=m[~m.P];table=[[y.A.sum(),(~y.A).sum()],[n.A.sum(),(~n.A).sum()]]
 odds,p=fisher_exact(table);ci=odds_ratio(table,kind='sample').confidence_interval()
 assert np.isclose(p,old[k+'_Fisher_p'])
 f=d if k=='pool' else d[d.cohort==m.cohort.iloc[0]]
 delta=(f.meanA_P-f.meanA_neg).dropna()
 co.append([k,len(m),len(y),*table[0],*table[1],odds,*ci,p,old[k+'_Fisher_q'],old['combined_p' if k=='pool' else k+'_depth_p'],old['combined_q' if k=='pool' else k+'_depth_q'],y.logA.mean(),n.logA.mean(),spearmanr(m.logP,m.logA).statistic,len(delta),(delta>0).sum(),wilcoxon(delta).pvalue])
co=pd.DataFrame(co,columns='cluster N P PA P_only A_only neither OR lower upper Fisher_p Fisher_q strat_p strat_q avgA_P avgA_neg cell_rho paired_n positive_pairs paired_Wilcoxon_p'.split())
print(co.to_string(index=False));co.to_csv('coexpression.csv',index=False)
from itertools import islice
from collections import Counter
def exact(x,y):
 n=len(x);u=2*rankdata(x)-n-1;v=2*rankdata(y)-n-1
 scale=np.linalg.norm(u)*np.linalg.norm(v)
 it=permutations(v.astype(int).tolist());counts=Counter()
 while batch:=list(islice(it,50000)):
  vals,ns=np.unique(np.array(batch)@u,return_counts=True)
  counts.update(dict(zip(vals,ns)))
 return u@v/scale,np.array(list(counts))/scale,np.array(list(counts.values()))/sum(counts.values())
results=[]
for tag,threshold,X,Y in [('primary',5,'A_expr','CD6_expr'),('all',1,'A_expr','CD6_expr'),('strict',10,'A_expr','CD6_expr'),('detection',5,'A_pct','CD6_pct'),('T_check',5,'A_expr','CD6_confirmed'),('double',5,'double_pct','CD6_expr')]:
 r=0;null=np.array([0.]);prob=np.array([1.]);N=0
 for name,f in d[(d.M>=threshold)&(d['T']>=30)].groupby('cohort'):
  n=len(f);rho,vs,ps=exact(f[X],f[Y])
  assert np.isclose(rho,spearmanr(f[X],f[Y]).statistic)
  results.append([tag,name,n,rho,ps[abs(vs)>=abs(rho)-1e-10].sum()])
  null=np.add.outer(null,n*vs).ravel();prob=np.multiply.outer(prob,ps).ravel();r+=n*rho;N+=n
 results.append([tag,'within_cohort_weighted',N,r/N,prob[abs(null)>=abs(r)-1e-10].sum()])
res=pd.DataFrame(results,columns=['method','cohort','n','rho','exact_p']);print(res.round(4).to_string(index=False));res.to_csv('association.csv',index=False)
