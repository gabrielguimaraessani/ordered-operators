"""Render the ambiguous interpolation and noisy calibration figures."""
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib import font_manager
import json
from pathlib import Path
P=Path(__file__).resolve().parent;R=P/'results'
font=Path('/usr/share/fonts/truetype/open-sans')
if font.exists():
    for f in font.glob('OpenSans-*.ttf'):font_manager.fontManager.addfont(str(f))
    plt.rcParams['font.family']='Open Sans'
navy='#152F46';teal='#00766E';orange='#BA4B1A';grey='#4F667B'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':grey,'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
from weak_probe import values
from fractions import Fraction
def curves():
    z=json.loads((R/'collision.json').read_text())
    nodes=np.array([float(Fraction(x)) for x in z['nodes']])
    x=np.r_[nodes,np.linspace(-1,1,2001)]
    def response(key):
        c,b,l,d,e,f,g,h=[float(Fraction(q)) for q in z[key]]
        return values(np.array([[c,b,1,l],[d,e,1,f]]),x)[:,-1,:]@np.array([g,h])
    a=response('theta_A');b=response('theta_B_center')
    assert max(abs(a[:8]-b[:8]))<1e-11
    pd.DataFrame({'x':x,'y_A':a,'y_B_center':b,'node':np.arange(len(x))<8}).to_csv(R/'curves.csv',index=False)
    print('Grid |gap|',max(abs(a-b)),x[np.argmax(abs(a-b))])
    return nodes,x[8:],a[:8],a[8:],b[8:]

def ambiguity(data):
    nodes,x,obs,a,b=data
    fig,(top,low)=plt.subplots(2,1,figsize=(9.05,5.25),gridspec_kw={'height_ratios':[1.08,1]},sharex=True)
    fig.subplots_adjust(left=.106,right=.97,top=.833,bottom=.12,hspace=.29)
    fig.text(.023,.937,'Eight observations, two different responses',weight='bold',fontsize=16.7)
    fig.text(.025,.877,'Two stages in each chain. Both curves pass through the same eight samples.',color=grey,fontsize=11.6)
    top.plot(x,a,color=teal,lw=3,label='Chain A')
    top.plot(x,b,color=orange,ls=(0,(4,3)),lw=1.85,label='Chain B')
    top.scatter(nodes,obs,color=navy,edgecolor='white',zorder=5,s=48,lw=.95)
    top.legend(loc='upper left',ncol=2,frameon=False,fontsize=10.8)
    top.set_ylabel('Response',size=11.5,labelpad=7)
    g=(a-b)*1000
    low.axhline(0,color=grey,linewidth=1)
    low.fill_between(x,g,0,color=teal,alpha=.13)
    low.plot(x,g,color=teal,lw=2.2)
    low.scatter(nodes,np.zeros_like(nodes),color=navy,edgecolor='white',zorder=5,s=44,lw=.95)
    for p in [low,top]:
        for xi in nodes:p.axvline(xi,ls=(0,(3,3)),color='#D2DBE1',lw=.9,zorder=0)
        p.set_xlim(-1.045,1.045);p.tick_params(length=0,labelsize=10.5)
        p.grid(axis='y',color='#E4EBF1',lw=.65,zorder=-2)
    i=np.argmax(abs(g))
    label='Gap at x = 0.315 is about 0.02537'
    y=0.75*g[i]
    low.annotate(label,(x[i],g[i]),xytext=(-.81,y),fontsize=11.7,weight='bold',color=teal,arrowprops={'arrowstyle':'->','color':teal,'lw':1.1,'connectionstyle':'arc3,rad=.11'})
    low.set_ylim(min(g)-4,max(g)+4)
    low.set_xticks(nodes,['−1','−5/7','−3/7','−1/7','1/7','3/7','5/7','1'])
    low.set_ylabel('1 000 × (A − B)',fontsize=11.5,labelpad=6)
    low.set_xlabel('Input x',fontsize=11.5)
    fig.savefig(R/'ambiguity.png',dpi=190);plt.close(fig)
def recovery():
    f=pd.read_csv(R/'joint.csv');s=pd.read_csv(R/'single.csv')
    v=pd.read_csv(R/'recovery.csv');v=v[v.method=='lah']
    fig,(a,b)=plt.subplots(1,2,figsize=(9.05,4.05))
    fig.subplots_adjust(left=.08,right=.967,top=.76,bottom=.2,wspace=.35)
    fig.text(.015,.93,'What changes when more outputs are available?',weight='bold',fontsize=15)
    fig.text(.017,.858,'Twenty synthetic products per order. Relative noise standard deviation of 0.00001.',fontsize=11.2,color=grey)
    a.set_title('Factors recovered out of 20',fontsize=11.8,pad=8,weight='bold',loc='left')
    b.set_title('Joint fit with all channels',fontsize=11.8,pad=8,weight='bold',loc='left')
    for j,(df,col,label) in enumerate([(s,'#849BAE','Joint, one'),(v,orange,'Linear, all'),(f,teal,'Joint, all')]):
        x=np.arange(3)+(j-1)*.243
        y=df[df.noise==1e-5].groupby('m').success.sum().values
        a.bar(x,y,width=.224,color=col,label=label)
        for h,w in zip(x,y):a.text(h,w+.7,str(w),ha='center',fontsize=10,color=col,weight='bold')
    a.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.145),fontsize=8.65,handlelength=1.1,frameon=False,columnspacing=.97,handletextpad=.3)
    a.set_ylim(0,23.7);a.set_yticks([0,5,10,15,20])
    a.set_xticks([0,1,2],['Order 2','Order 3','Order 4'])
    for key,col,label in [('rel_params',orange,'Factor error'),('outer',teal,'Output error')]:
        y=f[f.noise==1e-5].groupby('m')[key].median()
        b.plot(np.arange(3),100*y,lw=2.5,color=col,marker='o',label=label)
        for j,h in enumerate(100*y):b.text(j-(.115 if key=="rel_params" and j==1 else 0),h*(1.8 if key=='rel_params' else .38),f'{h:.2g}%',color=col,ha='center',fontsize=9.4,weight='bold')
    b.set_yscale('log');b.set_xlim(-.45,2.45);b.set_ylim(.00003,20)
    b.set_xticks([0,1,2],['Order 2','Order 3','Order 4'])
    b.set_yticks([1e-4,1e-3,1e-2,.1,1,10],['.0001%','.001%','.01%','.1%','1%','10%'])
    b.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.145),fontsize=9.3,frameon=False)
    for ax in [a,b]:
        ax.minorticks_off();ax.tick_params(length=0,labelsize=10);ax.set_axisbelow(True)
        ax.grid(axis='y',color='#E0E7EE',lw=.72)
    fig.savefig(R/'recovery.png',dpi=190);plt.close(fig)
if __name__=='__main__':
    data=curves();ambiguity(data);recovery()
