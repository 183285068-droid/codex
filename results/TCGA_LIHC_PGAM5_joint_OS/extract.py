import pandas as pd,numpy as np
b=pd.read_pickle('../data/b.pkl')
d=pd.read_csv('../data/c.csv',index_col=0)
assert d.index.equals(b.columns) and d.patient.is_unique and len(d)==357
g=pd.read_csv('M1.csv').gene
print(g[~g.isin(b.index)].tolist())
d.join(b.loc[list(g[g.isin(b.index)])+['PGAM5']].T).to_csv('input_CPM.csv')
