"""Figure for the frozen comparison. Run only after network_score.py."""
import os
os.environ["MPL_IGNORE_SYSTEM_FONTS"]="1"
import numpy as np
import json, time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
t0=time.process_time(),time.perf_counter()
def read(key):
    return json.loads((Path("records")/key).read_text())
q=read("contrasts.json")
graphs=q.get("graphs",q)
data=read('held_designs.json')['first']
edges=read('held_density.json')['edges']
blue="#165d94"
ochre="#bd4f15"
ink="#1b2c3d"
muted="#50677b"
pale="#d6dfe6"
plt.rcParams.update({"font.family":"DejaVu Sans","axes.titleweight":600,
 "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":ink})
fig=plt.figure(figsize=(12.4,7.9),facecolor='white')
fig.text(.048,.937,'Does changing the first locations improve the search?',fontsize=21,fontweight=650)
fig.text(.048,.887,'Two batches with one fifth of visits in the first. All six vertices are measured first on both networks.',fontsize=12,color=muted)
length=np.array([z/8 for _,_,z in edges])
a,b,c=length[:3]
x=(a*a+c*c-b*b)/(2*c)
y=np.sqrt(a*a-x*x)
v=np.array([[0.,0.],[x,y],[c,0.]])
directions=np.array([[-.84,-.54],[-.30,.954],[.97,-.243]])
directions/=np.linalg.norm(directions,axis=1)[:,None]
v=np.vstack((v,v+directions*length[3:,None]))
fig.text(.048,.814,'First 20 visits on the held-out graph',weight='bold',fontsize=14)
fig.text(.526,.814,'Loss relative to equal spacing',weight='bold',fontsize=14)
for row,(lab,title,color) in enumerate([("length","Equal arclength",blue),("density","Learned density",ochre)]):
    ax=fig.add_axes([.047,.485-.34*row,.435,.261])
    ax.set_aspect('equal','box')
    ax.axis('off')
    ax.set_title(title,fontsize=12,loc='left',color=color,pad=0)
    for i,j,z in edges:
        ax.plot(*v[[i,j]].T,lw=1.8,color='#96a7b6',zorder=1,solid_capstyle='round')
    for ei,dist in data[str((0,lab,.2))][6:]:
        i,j,z=edges[int(ei)]
        point=v[i]+(v[j]-v[i])*dist/(z/8)
        ax.scatter(*point,s=46,color=color,edgecolor='white',lw=.75,zorder=3)
    ax.scatter(*v.T,s=44,color=ink,marker="s",edgecolor='white',lw=.55,zorder=4)
    ax.margins(.06,.12)
fig.text(.049,.097,'Squares mark vertices. Dots mark the other first visits.',fontsize=10.2,color=muted)
# Two independent estimands on the same ratio scale.
ax=fig.add_axes([.695,.203,.243,.51])
items=[]
for gi,g in enumerate(["star","held"]):
    f=graphs[g]["all"]
    for i,budget in enumerate(("100","200")):
        for j,metric in enumerate(("gap","rec")):
            rec=f['by_budget'][budget][metric]['pairs']['density/length']['ratio']
            items.append((gi,budget,metric,rec,8-gi*5-i*2-.63*j))
ar=np.array([[z[3]['estimate'],*z[3]['ci95']] for z in items])
lo=min(np.log(.9),np.log(ar.min()))-.05
hi=max(np.log(1.12),np.log(ar.max()))+.05
span=hi-lo
ax.set_xscale('log')
ax.set_xlim(np.exp(lo-.045*span),np.exp(hi+.04*span))
ax.set_ylim(-.3,8.83)
ax.axvline(1,lw=1.3,c='#718395',ls=(0,(3,3)))
for sp in ax.spines.values():sp.set_visible(False)
ax.set_yticks([])
ax.minorticks_off()
ticks=[x for x in [.25,.35,.5,.7,.8,.9,1.,1.2,1.5,2,2.5,3,4,5,6,8,10,15,20] if lo<=np.log(x)<=hi]
used=[1.]
for t in sorted(ticks,key=lambda x:abs(np.log(x))):
    if min(abs(np.log(t/u)) for u in used)>span/5:used.append(t)
ax.set_xticks(sorted(used))
ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}×'))
ax.tick_params(axis='x',length=0,pad=9,labelsize=10)
for t in used:
    if t!=1:ax.axvline(t,lw=.8,color='#edf1f5',zorder=-1)
for gi,budget,metric,o,y0 in items:
    v=o['estimate']
    l,u=o['ci95']
    color=ochre if metric=='gap' else blue
    ax.plot([l,u],[y0,y0],color=color,lw=2.3,solid_capstyle='round')
    ax.scatter(v,y0,color=color,s=38,marker="o" if metric=="gap" else "D",edgecolor="white",lw=.65,zorder=3)
    trans=ax.get_yaxis_transform()
    ax.text(-.024,y0,'Best visit' if metric=='gap' else 'Recommendation',transform=trans,ha='right',va='center',fontsize=10,color=color)
    ax.text(1.034,y0,f'{v:.2f}',transform=trans,ha='left',va='center',fontsize=10,color=ink,weight=600)
    if metric=='gap':
        ax.text(-.69,y0-.315,budget,transform=trans,ha='left',va='center',fontsize=10.5,color=ink,weight='bold')
for y0,title in [(8.81,"Five-arm star"),(3.81,"Held-out graph")]:
    ax.text(-.69,y0,title,transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=12.5,weight=650)
fig.text(.526,.767,'Ratios above 1 favor equal spacing.',fontsize=11.3,color=muted)
fig.text(.526,.097,'Lines show paired 95% bootstrap intervals.',fontsize=10.2,color=muted)
fig.text(.048,.035,'Each graph uses 8,192 common latent fields. Counts of 100 and 200 include both batches. Lower loss is better.',fontsize=10,color=muted)
fig.savefig("allocation.png",dpi=175)
fig.savefig("allocation.svg")
print('chart',time.process_time()-t0[0],time.perf_counter()-t0[1])
