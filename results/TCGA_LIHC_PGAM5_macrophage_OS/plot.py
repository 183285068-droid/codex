import matplotlib.pyplot as plt,numpy as np,pandas as pd
from lifelines import KaplanMeierFitter
from scipy.stats import spearmanr
plt.rcParams.update({'font.family':'Noto Sans CJK JP','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#abb9c7','text.color':'#15344a','axes.labelcolor':'#15344a','font.size':10})
d=pd.read_csv('patients.csv');rng=np.random.default_rng(210)
def rmst(t,e):
 order=t.argsort(); t=t[order];e=e[order]
 ix,c=np.unique(t,return_index=True);death=np.add.reduceat(e,c)
 s=np.cumprod(1-death/(len(t)-c))
 return np.diff(np.minimum(np.r_[0,ix,60],60))@np.r_[1,s]
fig=plt.figure(figsize=(13,8))
fig.text(.065,.94,'TCGA-LIHC   /   总生存分析                                          HCC     •     357 人     /     130 例死亡',color='#137c79',weight='bold',fontsize=13)
fig.text(.065,.867,'两种估算均未通过单细胞验证，无法据此判断真实比例与生存的关系',weight='bold',fontsize=18)
fig.text(.065,.816,'按各模型输出的中位数分组。阴影为 95% 置信区间，短线标记删失。P 值来自全随访期双侧 log-rank 检验。',fontsize=11)
rows=[]
for j,(k,title,fn) in enumerate([('high','A    直接反卷积','high'),('proxy','B    亚群加权分数','composition')]):
 v=pd.read_csv('validation_'+fn+'.csv').dropna()
 rho=spearmanr(v.observed,v.predicted).statistic
 a=fig.add_axes([.075+j*.47,.38,.39,.328])
 z=d.dropna(subset=[k]);cut=z[k].median();p=pd.read_csv('KM.csv').query('indicator==@k').logrank_p.iloc[0]
 a.set_title(title+'     |     n = '+str(len(z)),loc='left',fontsize=14,pad=25,weight='bold')
 a.text(0,1.045,f'留一患者验证  ρ = {rho:.2f}   (n = 9)      •      生存比较  P = {p:.4f}',transform=a.transAxes,color='#944622')
 boot=[];point=[]
 for i,(tag,col) in enumerate([('低分组','#137e83'),('高分组','#c74836')]):
  u=z[(z[k]>cut)==i];t=u.days.values/30.4375;e=u.event.values
  point.append(rmst(t,e));boot.append([rmst(t[ix],e[ix]) for ix in rng.integers(0,len(u),(3000,len(u)))])
  f=KaplanMeierFitter().fit(t,e,label=tag)
  f.plot_survival_function(ax=a,color=col,lw=2,ci_alpha=.12,show_censors=True,censor_styles={'marker':'|','ms':5,'mew':.8})
  for month in range(0,61,12):a.text(month,-.34-i*.09,str((t>=month).sum()),transform=a.get_xaxis_transform(),ha='center',color=col)
  a.text(-.045,-.34-i*.09,tag,transform=a.transAxes,ha='right',color=col)
 lo,hi=np.percentile(np.subtract(boot[1],boot[0]),[2.5,97.5])
 rows.append([k,*point,point[1]-point[0],lo,hi])
 a.set(xlim=(0,60),ylim=(0,1.02),xticks=range(0,61,12),xlabel='随访时间（月）',ylabel='总生存概率')
 a.legend(frameon=False,loc='lower left');a.grid(axis='y',alpha=.18)
 a.text(0,-.61,f'5 年限制平均生存时间差（高 − 低）  {point[1]-point[0]:.1f} 月   [95% CI  {lo:.1f}, {hi:.1f}]',transform=a.transAxes,fontsize=10)
fig.text(.067,.073,'图下两行是各时间点的在险人数。两种方法分别有 61 人和 22 人无法估算巨噬细胞分母，分析人群有所不同。',fontsize=10)
fig.text(.067,.033,'单细胞参考为 GSE149614。分数仅用于方法探索，不能将高分组解释为已证实的 PGAM5 高表达巨噬细胞高比例组。',fontsize=10)
pd.DataFrame(rows,columns='indicator low_months high_months difference lower upper'.split()).to_csv('RMST.csv',index=False)
for ext in ['png','pdf']:fig.savefig('OS.'+ext,dpi=200)
