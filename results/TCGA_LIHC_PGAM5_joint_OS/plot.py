import numpy as np,pandas as pd, matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from matplotlib.ticker import PercentFormatter
ink='#17334b';teal='#008375';red='#c33739'
plt.rcParams.update({'font.family':'Noto Sans CJK JP','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aec2cc','text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'font.size':10,'axes.titlepad':12})
d=pd.read_csv('patients.csv');m=pd.read_csv('KM.csv').query('panel=="core"').set_index('group')
f=plt.figure(figsize=(14,9))
f.text(.065,.94,'TCGA-LIHC     /     总生存 OS                                      357 名肝细胞癌患者     •     130 例死亡',color=teal,weight='bold',size=13)
f.text(.065,.875,'增殖评分与 PGAM5 双高组在第一年出现明显生存差距',size=21,weight='bold')
f.text(.065,.827,'双高组与双低组的 1 年总生存率分别为 66.2% 和 93.9%。前 5 年内，双高组平均生存时间短 12.9 个月（95% CI 6.1–19.4）。',size=12)
a=f.add_axes([.102,.36,.466,.377]);b=f.add_axes([.692,.493,.26,.245]);c=f.add_axes([.692,.149,.26,.213])
for ax,title in zip([a,b,c],['A    四组总生存曲线     |     全程 log-rank P = 0.00026','B    中位数联合分组    ρ = 0.393','C    前 5 年限制平均生存时间差']):
 ax.set_title(title,loc='left',weight='bold',size=12)
keys=['LL','LH','HL','HH'];colors=[teal,'#8061ae','#c18019',red];labels=['双低','仅 PGAM5 高','仅评分高','双高']
for i,(k,color,name) in enumerate(zip(keys,colors,labels)):
 u=d[d.core_group==k]
 km=KaplanMeierFitter().fit(u.days/30.4375,u.event,label=f'{name}  (n={len(u)})')
 km.plot_survival_function(ax=a,color=color,lw=2,ci_show=False,show_censors=True,censor_styles={'marker':'|','ms':4,'mew':.75})
 y=-.32-.083*i
 a.text(-.025,y,name,color=color,transform=a.transAxes,ha='right')
 for t in range(0,61,12):a.text(t,y,str(m.at[k,'risk'+str(t)]),transform=a.get_xaxis_transform(),ha='center',color=color)
 b.scatter(u.core,np.log2(1+u.PGAM5),s=14,c=color,alpha=.79,lw=0)
a.set(xlim=(0,60),ylim=(0,1.025),xticks=range(0,61,12),xlabel='随访时间（月）',ylabel='总生存率')
a.yaxis.set_major_formatter(PercentFormatter(1));a.grid(axis='y',alpha=.22);a.legend(frameon=False,ncol=2,loc='lower left',fontsize=9)
a.text(0,-.24,'在险人数',weight='bold',transform=a.transAxes)
b.axvline(d.core.median(),ls='--',color=ink,lw=.8);b.axhline(np.log2(1+d.PGAM5.median()),ls='--',color=ink,lw=.8)
b.set(xlabel='13 基因增殖评分',ylabel='PGAM5   log2(CPM + 1)')
v=pd.read_csv('pairwise.csv').query('panel=="core" and ref=="LL"')
c.axvline(0,color=ink,lw=.8,ls='--')
for j,r in enumerate(v.itertuples()):
 c.plot([r.lo,r.hi],[j,j],color=colors[j+1],lw=2);c.scatter(r.diff_RMST60,j,c=colors[j+1],s=46)
 c.text(r.diff_RMST60,j-.19,f'{r.diff_RMST60:.1f}',color=colors[j+1],ha='center')
c.set(yticks=range(3),yticklabels=labels[1:],ylim=(2.45,-.65),xlabel='与双低组之差（月）及 95% CI')
f.text(.065,.041,'短竖线表示删失。评分来自整块组织，可能包含肿瘤细胞增殖信号。校正年龄、性别及分期后，二分交互 P = 0.158，连续交互 P = 0.489。',size=10)
for ext in ['png','pdf']:f.savefig('joint_OS.'+ext,dpi=220)
