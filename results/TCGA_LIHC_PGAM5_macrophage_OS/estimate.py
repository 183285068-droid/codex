import pandas as pd,numpy as np,scipy.sparse as sp
from scipy.optimize import nnls
from scipy.stats import spearmanr
d=pd.read_csv('data/cells.csv',index_col=0)
x=sp.load_npz('data/sc.npz');g=pd.read_csv('data/genes',header=None,keep_default_na=False)[0]
b=pd.read_pickle('data/b.pkl')
ok=g.isin(b.index)&~g.duplicated(False)&~g.str.startswith(('RPL','RPS','MT-','IGK','IGH','IGL'))&(x.getnnz(0)>=80)
x=x[:,ok.values].astype(float);g=g[ok].to_numpy()
m=d.celltype.eq('MAC');pg=d.pg*1e4/d.umi
def estimate(train,target,mode,save=False):
 cut=pg[train&m&(pg>0)].median() if mode=='high' else 0
 label=d.celltype.copy();label[m&(pg>cut)]='high'
 types=sorted(label.unique());ix=types.index('high');jx=types.index('MAC')
 z=pd.get_dummies(label,dtype=float).values*train.to_numpy()[:,None]
 # Mean counts per cell, marker selection based on CPM
 ref=(x.T@z)/z.sum(0)
 cpm=ref/(d.umi.values@z/z.sum(0))*1e6
 score=(cpm+1)/(cpm.sum(1,keepdims=True)-cpm+5)*np.sqrt(cpm)
 markers=np.unique(np.r_[score.argsort(axis=0)[-45:].flatten(),np.where(g=='PGAM5')[0]])
 A=ref[markers];scale=A.max(1)
 A=A/scale[:,None]
 if save:
  pd.DataFrame(ref[markers],index=g[markers],columns=types).to_csv('reference_'+mode+'.csv')
  print(mode,cut,label.value_counts().to_dict())
 Y=target[markers]
 out=[]
 for y in Y.T:
  w=nnls(A,y/scale)[0];w=w/w.sum()
  mass=w[ix]+w[jx]
  out.append([mass,w[ix],w[ix]/mass if mass>1e-8 else np.nan])
 return np.array(out)
result=pd.read_csv('data/c.csv',index_col=0)
for mode in ['high','positive']:
 val=[]
 for p in sorted(d.patient.unique()):
  test=d.patient.eq(p);Y=x[test.values].sum(0).A1[:,None]
  pred=estimate(~test,Y,mode)[0]
  cut=pg[~test&m&(pg>0)].median() if mode=='high' else 0
  val.append([p,(test&m).sum(),(pg[test&m]>cut).mean(),*pred])
 v=pd.DataFrame(val,columns=['donor','mac_n','observed','mac','all_fraction','predicted'])
 print(v, v[['observed','predicted']].corr('spearman'))
 v.to_csv('validation_'+mode+'.csv',index=False)
 Y=b.loc[g].values
 # match average gene levels across platforms with an HCC mixture prior
 prior={'Hepatocyte':.65,'MAC':.08,'Myeloid':.04,'B':.03,'T/NK':.10,'Endothelial':.05,'Fibroblast':.05}
 weights=d.celltype.map(prior)/d.celltype.map(d.celltype.value_counts())
 expected=x.T@weights.values
 calibrated=Y/np.maximum(Y.mean(1,keepdims=True),.1)*expected[:,None]
 vals=estimate(d.patient.notna(),calibrated,mode,True)
 print(pd.DataFrame(vals).describe(),(vals[:,2]==0).sum(),(vals[:,2]==1).sum())
 result[[mode+'_mac',mode+'_all',mode]]=vals
result['bulk_PGAM5_CPM']=b.loc['PGAM5']
result.to_csv('estimates.csv')
