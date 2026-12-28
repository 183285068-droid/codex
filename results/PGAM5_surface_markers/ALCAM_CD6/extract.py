# Run with GEO supplementary files and repository annotations in the input directory.
import sys,pandas as pd,numpy as np,scipy.io as io,scipy.sparse as sp
from pathlib import Path
base=Path(sys.argv[1])
genes=['CD6','ALCAM','PGAM5','CD3D','CD3E','TRAC']
for k in ['8','1']:
 d=pd.read_csv(base/f'anno{k}.gz',index_col='cell_id')
 if k=='8':
  d=d[d.cell_type_EN=='T cells'].copy()
  b=pd.read_table(base/'barcodes.tsv.gz',header=None)[0]
  g=pd.read_table(base/'features.tsv.gz',header=None)[1]
  x=io.mmread(base/'matrix.mtx.gz').T.tocsr()
  assert x.nnz==180199647
 else:
  d=d[d.cell_type=='T cells'].copy();d['patient_id']=d.patient
  b=pd.read_csv(base/'cells.csv').Cell
  g=pd.read_csv(base/'genes',header=None,keep_default_na=False)[0]
  x=sp.load_npz(base/'sc.npz')
 assert b.is_unique and d.index.is_unique and x.shape==(len(b),len(g))
 i=pd.Index(b).get_indexer(d.index);assert min(i)>=0
 m=pd.read_csv('../M'+k+'_input.csv.gz',index_col=0)
 j=pd.Index(b).get_indexer(m.index);assert min(j)>=0
 assert not len(d.index.intersection(m.index))
 for gene in genes:
  assert (g==gene).sum()==1,gene
  v=x[:,(g==gene).values].toarray().ravel()
  d[gene]=v[i]
  if gene in ('ALCAM','PGAM5'):assert np.array_equal(v[j],m['PGAM5_counts' if gene=='PGAM5' else gene])
 print(k,len(d),d.CD6.sum(),(d.total_counts==x[i].sum(1).A1).mean(),flush=True)
 assert np.array_equal(d.total_counts,x[i].sum(1).A1)
 d[['patient_id','total_counts']+genes].to_csv('T'+k+'.csv.gz')
 del x
