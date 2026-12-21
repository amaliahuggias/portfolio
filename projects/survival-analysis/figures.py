import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from scipy.stats import norm
mpl.rcParams.update({'font.size':12,'text.color':'#203a40','axes.labelcolor':'#203a40','xtick.color':'#435960','ytick.color':'#435960','axes.edgecolor':'#bccdce','axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,'svg.fonttype':'none','font.family':'DejaVu Sans'})
a,b=np.split(np.loadtxt('risk-set-counts.csv',skiprows=1,usecols=(1,2,3,4),delimiter=','),2)
p=a+b;p[:,0]/=2
teal='#105d69';orange='#b75320';grey='#526b71'
def km(x):
 m,n,d,c=x.T;s=np.cumprod(1-d/n);h=norm.ppf(.975)*np.sqrt(np.cumsum(d/n/(n-d)))
 return [np.r_[0,m],np.r_[1,s],np.r_[1,s*np.exp(-h)],np.r_[1,np.minimum(1,s*np.exp(h))]]
def area(x,t):
 m,s,*_=km(x);k=m<t
 return np.diff(np.r_[m[k],t])@s[k]
# Independent Greenwood covariance check for the RMST difference.
# Run in the CSV folder with Python, numpy, scipy and matplotlib.
for t in [6,12,18]:
 var=0
 for x in a,b:
  m,n,d,c=x[x[:,0]<t].T;w=np.diff(np.r_[0,m,t])*np.r_[1,np.cumprod(1-d/n)]
  g=np.r_[0,np.cumsum(d/n/(n-d))]
  var+=w@np.minimum.outer(g,g)@w
 print(t, area(a,t)-area(b,t)+norm.ppf([.025,.975])*np.sqrt(var))
for lang in ['es','en']:
 def tr(s,e):return s if lang=='es' else e
 def save(name):
  fig.savefig(''+name+'-'+lang+'.svg',bbox_inches='tight',pad_inches=.18)
  plt.close(fig)
 fig,ax=plt.subplots(figsize=(9.4,3.8))
 ax.set(xlim=(0,15),ylim=(-.6,3.95),xticks=[0,3,6,9,12,15],yticks=[3,2,1,0],yticklabels=['A','B','C','D'],xlabel=tr('Mes del estudio','Study month'))
 ax.grid(axis='x',color='#e2ebeb');ax.axvline(12,ls='--',color=grey,ymax=.90)
 ax.text(12,3.74,tr('Cierre','Study end'),ha='center',weight='bold',color=grey)
 for i,(l,r,s,e) in enumerate([(0,6,'Fallecimiento','Death'),(4,12,'Censura al cierre','Censored at study end'),(2,8,'Fin del seguimiento','Last contact'),(1,12,'Evento posterior excluido','Later death excluded')]):
  y=3-i;ax.plot([l,r],[y,y],lw=3,color=teal);ax.plot(l,y,'o',color=teal,ms=6)
  ax.text(l+.1,y+.17,tr(s,e),fontsize=11)
  ax.plot(r,y,'X' if not i else '+',ms=12,mew=2,color=orange if not i else teal)
 ax.plot([12,14],[0,0],ls=':',lw=2,color=grey);ax.plot(14,0,'X',ms=10,color=grey)
 save('follow-up')
 for key in ['overall','groups','rmst']:
  single=key=='overall';r=key=='rmst';limit=12 if r else 24
  fig,ax=plt.subplots(figsize=(9.4,4.7 if r else 5.55))
  ax.set(xlim=(-.15,limit+.25),ylim=(-.01,1.04),xticks=np.arange(0,limit+1,3 if r else 6),yticks=np.arange(0,1.01,.25),yticklabels=[str(v)+'%' for v in (0,25,50,75,100)],ylabel=tr('Supervivencia estimada','Estimated survival'),xlabel=tr('Meses desde la incorporación','Months since enrolment'))
  ax.grid(axis='y',color='#dee8e8')
  if not r:
   ax.axhline(.5,ls=':',color=grey);ax.axvline(12,ls='--',color=grey,lw=1.2)
  sets=[(p,teal,tr('Total','Overall'))] if single else [(a,teal,'AZT'),(b,orange,'Placebo')]
  for i,(x,col,label) in enumerate(sets):
   m,s,lo,hi=km(x);k=m<=limit
   ax.step(m[k],s[k],where='post',color=col,lw=2.6,label=label)
   if r:
    if not i:ax.fill_between(m[k],0,km(b)[1][k],step='post',color='#e9efef')
    else:ax.fill_between(m[k],s[k],km(a)[1][k],step='post',color='#80c7bd',alpha=.7)
   else:
    ax.fill_between(m,lo,hi,step='post',color=col,alpha=.12)
    j=np.r_[False,x[:,3]>0];ax.plot(m[j],s[j],'+',ms=10,mew=1.8,color=col)
    y=-.34-.098*i
    ax.text(-.047,y,label,transform=ax.transAxes,ha='right',color=col,weight='bold',fontsize=11)
    for t in range(0,25,6):
     ax.text(t,y,str(int(x[x[:,0]>=t,1][0])),transform=ax.get_xaxis_transform(),ha='center',color=col,fontsize=11)
    if not i:ax.text(0,-.245,tr('Personas en riesgo justo antes de cada mes','Participants at risk just before each month'),transform=ax.transAxes,fontsize=11,weight='bold')
  if r:
   ax.text(10.55,.56,tr('3,24 meses','3.24 months'),ha='center',weight='bold',color='#124c51')
   ax.text(6,.17,tr('Área común a los dos grupos','Area shared by both groups'),ha='center',color=grey)
  if not single:ax.legend(loc='lower left',frameon=False,ncol=2,fontsize=11)
  save(key)
