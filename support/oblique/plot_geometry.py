"""Draw the two coordinate descriptions of a rational positive control."""
from fractions import Fraction as F
from random import Random
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from audit_geometry import make

base=Path(__file__).resolve().parent
p,b=F(1,5),F(12,25)
fixed,mid,_,slots,_,_=make(p,b,Random(13))
p,b=float(p),float(b)
def physical(y,z):
    return 3*p*y+z-b,np.sqrt(3)*(1-y+p*z)
def limits(y):
    return np.vstack((((1+3*p)*y-b)/(1-p),((1-3*p)*y+b)/(1+p),(1-y)/p))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                     'axes.spines.right':False,'axes.spines.top':False})
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.15,2.75),gridspec_kw={'width_ratios':[1,1.16]})
fig.subplots_adjust(left=.04,right=.98,bottom=.17,top=.87,wspace=.21)
h=np.linspace(b/(1+3*p),1,1001)
d=np.maximum(np.min(limits(h),axis=0),0)
hh=np.r_[h,h[::-1]];zz=np.r_[d,-d[::-1]]
ax.fill(*physical(hh,zz),color='#e3edf1')
ax.plot([0,1,-1,0],[np.sqrt(3),0,0,np.sqrt(3)],color='#253d4b',lw=1.25)
ax.plot(*physical(np.array([.10,1.08]),np.zeros(2)),color='#5a6373',lw=.85,ls=(0,(5,3)))
for i,(y,d0) in enumerate(slots):
    y,d0=float(y),float(d0)
    if i!=fixed:
        ax.plot(*physical(np.array([y,y]),np.array([-d0,d0])),color='#97a9af',lw=.6)
    for z in {d0,-d0}:
        ax.scatter(*physical(y,z),s=15,color='#275a70',zorder=5)
for u,s0 in ((-.5,.5),(.5,.5),(0,1)):
    ax.scatter(u,np.sqrt(3)*(1-s0),s=28,color='#aa421f',edgecolor='white',linewidth=.5,zorder=6)
ax.set_aspect('equal');ax.axis('off');ax.set_title('Reflection in the physical triangle',fontsize=10)
bx.fill_between(h,0,d,color='#e3edf1')
bx.plot(h,d,lw=1.3,color='#253d4b')
for i,(y,d0) in enumerate(slots):
    y,d0=float(y),float(d0)
    bx.scatter(y,d0,s=24,color='#aa421f' if i in mid else '#275a70',zorder=4,
               edgecolor='white',linewidth=.4)
for j,label in enumerate(('L','M','R')):
    active=(np.argmin(limits(h),axis=0)==j)
    sub=h[active]
    if len(sub):
        y=float(np.mean(sub));dv=np.min(limits(np.array([y])))
        bx.text(y,dv+.045,label,ha='center',fontsize=9)
bx.set(xlabel='ordered height $y$',ylabel='offset $d$',xlim=(.23,1.025),ylim=(-.022,.88))
bx.set_yticks([0,.2,.4,.6,.8]);bx.set_title('One representative per orbit',fontsize=10)
bx.tick_params(length=3,color='#70818b')
fig.savefig(base/'oblique-geometry.pdf',metadata={'Title':'An oblique reflection and its ordered orbits','Author':''})

