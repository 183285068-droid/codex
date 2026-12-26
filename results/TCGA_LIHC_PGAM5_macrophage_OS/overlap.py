import pandas as pd
from lifelines.statistics import logrank_test
d=pd.read_csv('patients.csv').dropna(subset=['high','proxy'])
print(len(d),d[['high','proxy']].corr('spearman'))
for k in ['high','proxy']:
 a=d[d[k]>d[k].median()];b=d[d[k]<=d[k].median()]
 print(k,len(a),len(b),logrank_test(a.days,b.days,a.event,b.event).p_value)
