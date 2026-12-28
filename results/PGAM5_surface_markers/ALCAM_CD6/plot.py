import pandas as pd,numpy as np,matplotlib.pyplot as plt
ink='#19334b';teal='#007e79';red='#c54832';blue='#4468a3';grey='#8596a7'
plt.rcParams.update({'font.family':'Noto Sans CJK JP','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b8c7cd','text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'font.size':10,'axes.titlepad':12})
d=pd.read_csv('matched.csv');r=pd.read_csv('association.csv');c=pd.read_csv('coexpression.csv')
f=plt.figure(figsize=(14,10))
f.text(.065,.947,'HCC   /   GSE149614 + GSE202642       •       365 个增殖型巨噬细胞     /     21,371 个 T 细胞',size=12,weight='bold',color=teal)
f.text(.065,.89,'PGAM5 检出细胞更常检出 ALCAM，样本间 ALCAM 与 T 细胞 CD6 未见稳定关联',size=18,weight='bold')
def panel(x,y,title):
 a=f.add_axes([x,y,.365,.236]);a.set_title(title,loc='left',size=13,weight='bold');a.set_axisbelow(True);a.grid(axis='y',alpha=.19);return a
a=panel(.09,.57,'A    增殖型巨噬细胞内的 ALCAM 检出率')
for j,(lab,col,num,den) in enumerate([('PGAM5 未检出',grey,c.A_only,c.N-c.P),('PGAM5 检出',teal,c.PA,c.P)]):
 x=np.arange(3)+.18*(2*j-1);v=100*num/den
 a.bar(x,v,.33,label=lab,color=col)
 for i in range(3):a.text(x[i],v[i]+2,f'{v[i]:.1f}%\n{num[i]}/{den[i]}',ha='center',fontsize=9)
a.set(ylim=(0,113),xticks=range(3),xticklabels=['GSE149614 · M1','GSE202642 · M8','合并'],ylabel='检出率 (%)',yticks=range(0,101,25))
a.legend(frameon=False,ncol=2,loc='upper left',fontsize=9)
a=panel(.575,.57,'B    同一样本内的 ALCAM 平均表达变化')
for i,(name,u) in enumerate(d.dropna(subset=['meanA_P','meanA_neg']).groupby('cohort')):
 for row in u.itertuples():
  a.plot([3*i,3*i+1],[row.meanA_neg,row.meanA_P],'-o',ms=4,lw=1.3,color=red if row.meanA_P>row.meanA_neg else blue,alpha=.7)
 a.text(i*.51+.24,.95,name,ha='center',transform=a.transAxes,weight='bold')
a.set(xticks=[0,1,3,4],xticklabels=['PGAM5 未检出','检出','PGAM5 未检出','检出'],ylabel='平均 log(1 + CP10k)',xlim=(-.6,4.6));a.set_ylim(top=a.get_ylim()[1]*1.2)
f.text(.07,.495,'合并 Fisher P = 0.0010，BH q = 0.0522。患者及深度分层后 q = 0.620。',size=10)
f.text(.55,.495,'每线一个样本，8/15 个样本上升（红），配对 Wilcoxon P = 0.638。',size=10)
for i,(name,u) in enumerate(d[d.main].groupby('cohort')):
 row=r[(r.method=='primary')&(r.cohort==name)].iloc[0]
 a=panel(.09+.485*i,.155,f'{"CD"[i]}    {name}    n = {len(u)}      ρ = {row.rho:.3f}     P = {row.exact_p:.3f}')
 for v in u.itertuples():
  a.scatter(v.A_expr,v.CD6_expr,s=42,color=[teal,blue][i])
  dx,dy={'HCC04':(-6,7),'HCC08':(-6,-9),'HCC02':(-6,-10),'HCC03':(6,-6),'HCC07':(-5,6),'HCC09':(-6,5),'1a-0727':(-5,7)}.get(v.patient,(6,5))
  a.annotate(v.patient,(v.A_expr,v.CD6_expr),xytext=(dx,dy),textcoords='offset points',ha='right' if dx<0 else 'left',fontsize=9)
 a.margins(x=.1,y=.19);a.set(xlabel='增殖型巨噬细胞 ALCAM   log2(CPM + 1)',ylabel='T 细胞 CD6   log2(CPM + 1)')
f.text(.065,.061,'C、D 每点为同一肿瘤样本的两类细胞汇总表达，要求至少 5 个增殖型巨噬细胞及 30 个 T 细胞。两图坐标范围不同。',size=10)
f.text(.065,.026,'队列内 Spearman ρ 按样本数加权为 0.026，双侧精确置换 P = 0.935。转录本共检出或样本相关性不能证明细胞接触、蛋白结合或信号传递。',size=10)
for ext in ['png','pdf']:f.savefig('PGAM5_ALCAM_CD6.'+ext,dpi=220)
