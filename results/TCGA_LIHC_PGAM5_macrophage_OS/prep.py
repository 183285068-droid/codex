import numpy as np,pandas as pd,gzip,scipy.sparse as sp
d=pd.read_table('data/metadata.updated.gz',index_col=0)
m=pd.read_csv('data/mac.gz',index_col=0)
with gzip.open('data/scRNAseq.S71915.count.gz') as f:
 b=f.readline().decode().strip().split('\t')
 d=d.loc[b];sel=np.where(d.site=='Tumor')[0];d=d.iloc[sel].copy()
 d.loc[m.index,'celltype']='MAC'
 genes=[]; blocks=[];arr=[]
 for l in f:
  name,v=l.split(b'\t',1);genes.append(name.decode())
  v=v.rstrip()
  if len(v)==2*len(b)-1:x=np.frombuffer(v,dtype=np.uint8)[::2]-48
  else:x=np.fromstring(v,dtype=np.int32,sep='\t')
  assert x.size==len(b)
  arr.append(x[sel].astype('int32'))
  if len(arr)==500:blocks.append(sp.csr_matrix(np.stack(arr)));arr=[]
 if arr:blocks.append(sp.csr_matrix(np.stack(arr)))
 x=sp.vstack(blocks).T.tocsr()
 d['umi']=x.sum(1).A1;d['pg']=x[:,genes.index('PGAM5')].toarray().ravel()
 print((d.loc[m.index,'pg']==m.PGAM5_counts).mean(),d.groupby('celltype').pg.agg(['size','mean','sum']))
 print(pd.crosstab(d.loc[m.index,'patient'],d.loc[m.index,'pg']))
 d.to_csv('data/cells.csv');pd.Series(genes).to_csv('data/genes',index=False,header=False);sp.save_npz('data/sc.npz',x,compressed=False)
