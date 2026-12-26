import pandas as pd,numpy as np
c=pd.read_table('data/clinical.tsv.gz').set_index('sample')
s=pd.read_table('data/survival.tsv.gz').set_index('sample')
b=pd.read_table('data/counts.gz',index_col=0)
print(b.shape,c.index.is_unique,s.index.is_unique)
x=c.reindex(b.columns).join(s)
x=x[x.index.str[13:15]=='01']
print(len(x),x['primary_diagnosis.diagnoses'].value_counts(dropna=False))
x=x[x['primary_diagnosis.diagnoses'].str.startswith('Hepatocellular carcinoma',na=False)]
print(len(x),x.OS.notna().sum())
x=x[x.OS.notna()&(x['OS.time']>0)].sort_index()
print(x[x._PATIENT.duplicated(False)].index)
x=x.drop_duplicates('_PATIENT')
x=x[['_PATIENT','OS.time','OS','age_at_index.demographic','gender.demographic','ajcc_pathologic_stage.diagnoses','primary_diagnosis.diagnoses']]
x.columns=['patient','days','event','age','sex','stage','diagnosis'];print(x.describe())
x.to_csv('data/c.csv',index_label='sample')
g=pd.read_table('data/map').set_index('id').gene
b=2**b[x.index]-1
print(abs(b-b.round()).max().max())
b=b.div(b.sum())*1e6
b.index=g.reindex(b.index);b=b.groupby(level=0).sum();print(b.shape,b.loc['PGAM5'].describe())
b.to_pickle('data/b.pkl')
