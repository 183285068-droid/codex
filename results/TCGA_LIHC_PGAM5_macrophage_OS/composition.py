import pandas as pd,numpy as np,scipy.sparse as sp
from scipy.optimize import nnls
d=pd.read_csv('data/cells.csv',index_col=0);m=pd.read_csv('data/mac.gz',index_col=0)
d.loc[m.index,'celltype']=m.mac_cluster
x=sp.load_npz('data/sc.npz');g=pd.read_csv('data/genes',header=None,keep_default_na=False)[0]
b=pd.read_pickle('data/b.pkl')
ok=g.isin(b.index)&~g.duplicated(False)&~g.str.startswith(('RPL','RPS','MT-','IGK','IGH','IGL','PGAM5'))&(x.getnnz(0)>=80)
x=x[:,ok.values].astype(float);g=g[ok].to_numpy()
pg=d.pg*1e4/d.umi;mac=d.index.isin(m.index)
def fit(train,Y,save=False):
 z=pd.get_dummies(d.celltype,dtype=float);types=z.columns;mi=types.str.fullmatch('M[0-8]')
 z=z.values*train.to_numpy()[:,None]
 ref=(x.T@z)/z.sum(0)
 cpm=ref/(d.umi.values@z/z.sum(0))*1e6
 score=cpm**1.5/(cpm.sum(1,keepdims=True)-cpm+5)
 markers=np.unique(score.argsort(axis=0)[-40:].flatten())
 A=ref[markers];scale=A.max(1)
 A=A/scale[:,None]
 cut=pg[train&mac&(pg>0)].median()
 rates=(pg.gt(cut).astype(float).values@z/z.sum(0))[mi]
 pos=(pg.gt(0).astype(float).values@z/z.sum(0))[mi]
 if save:
  print(cut,rates)
  pd.DataFrame(ref[markers],index=g[markers],columns=types).to_csv('subtype_reference.csv')
  pd.DataFrame(dict(cluster=types[mi],n=z.sum(0)[mi],high=rates,positive=pos)).to_csv('rates.csv',index=False)
 out=[]
 for y in Y[markers].T:
  w=nnls(A,y/scale)[0];w=w/w.sum()
  mass=w[mi].sum()
  f=w[mi]/mass if mass>1e-8 else np.full(mi.sum(),np.nan)
  out.append([mass,f@rates,f@pos,*f])
 return np.array(out),cut
val=[]
for p in sorted(d.patient.unique()):
 test=d.patient.eq(p);Y=x[test.values].sum(0).A1[:,None]
 pred,cut=fit(~test,Y)
 val.append([p,(test&mac).sum(),(pg[test&mac]>cut).mean(),pred[0,1],pred[0,0]])
v=pd.DataFrame(val,columns=['donor','mac_n','observed','predicted','mac'])
print(v,v[['observed','predicted']].corr('spearman'));v.to_csv('validation_composition.csv',index=False)
result=pd.read_csv('estimates.csv',index_col=0)
for h in [.65,.45,.8]:
 prior={'Hepatocyte':h,'MAC':.08,'Myeloid':.04,'B':.03,'T/NK':.10,'Endothelial':.05,'Fibroblast':.05}
 lab=d.celltype.mask(mac,'MAC')
 weights=lab.map(prior)/lab.map(lab.value_counts())
 weights[lab!='Hepatocyte']*=(1-h)/.35
 expected=x.T@weights.values
 Y=b.loc[g].values
 calibrated=Y/np.maximum(Y.mean(1,keepdims=True),.1)*expected[:,None]
 vals,_=fit(d.patient.notna(),calibrated,h==.65)
 if h==.65:result[['mac','proxy','pos_proxy']+['M'+str(i) for i in range(9)]]=vals
 else:result['mix'+str(h)]=vals[:,1]
print(result.proxy.describe()); print(result.proxy.value_counts().head())
result.to_csv('patients.csv')
