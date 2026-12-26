"""Mathematische Zeichnungen zum Beweis V23. Keine externen Bilddateien."""
from pathlib import Path
import re
import sys
import math

import numpy as np
import plotstyle
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, PathPatch
from matplotlib.path import Path as Curve
from matplotlib import rcParams

ROOT = Path(__file__).resolve().parents[1]
DST = ROOT/'beweis'/'grafik'
WORK = ROOT/'results'/'v23_work'/'grafik'
sys.path.insert(0,str(DST.parent))
from lokal import patches
from gegenprobe import count

INK='#182F43'
TEAL='#0F736E'
SOFT='#E8F5F2'
ACC='#A64527'
MUTED='#536B7E'
GRID='#9BB1BE'
FAINT='#D0DFE5'
WHITE='#ffffff'
P=['#1965A3','#F9C747','#128169','#C1454E']
TC=[WHITE,INK,WHITE,WHITE]


def setup():
    plotstyle.setup()
    rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
                     'svg.fonttype':'path','svg.hashsalt':'vierfarben-23',
                     'pdf.fonttype':42})
    DST.mkdir(exist_ok=True,parents=True)
    WORK.mkdir(exist_ok=True,parents=True)


def axis(w,h,scale=0.8):
    fig=plt.figure(figsize=(w*scale,h*scale))
    ax=fig.add_axes([0,0,1,1],xlim=(0,w),ylim=(0,h),aspect='equal')
    ax.set_axis_off()
    return fig,ax


def store(fig,name):
    fig.savefig(DST/f'{name}.svg',metadata={'Date':None})
    fig.savefig(WORK/f'{name}.png',dpi=155)
    fig.savefig(WORK/f'{name}.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


def seg(ax,a,b,c=INK,width=1.4,style='-'):
    ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=width,linestyle=style,
            zorder=1,solid_capstyle='round')


def label(ax,at,t,c=INK,size=10,bold=False):
    ax.text(*at,t,color=c,fontsize=size,fontweight='bold' if bold else 'normal',
            ha='center',va='center',zorder=6)


def node(ax,at,t=None,bg=WHITE,fg=INK,stroke=INK,r=.132,size=9.3,em=False,width=1.15):
    if em:
        ax.add_patch(Circle(at,r+.049,facecolor=WHITE,edgecolor=INK,lw=1.15,zorder=2))
    ax.add_patch(Circle(at,r,facecolor=bg,edgecolor=stroke,lw=width,zorder=3))
    if t is not None: label(ax,at,t,fg,size,True)


def layout(K,center,rad=1,phase=0):
    n,k=len(K.adj),K.ring
    A=np.eye(n)
    B=np.zeros((n,2))
    t=math.pi/2+phase-np.arange(k)*2*math.pi/k
    B[:k]=np.stack((np.cos(t),np.sin(t)),axis=1)*rad
    for v in K.core:
        A[v-1,[x-1 for x in K.adj[v]]] = -1/len(K.adj[v])
    p=np.linalg.solve(A,B)+np.asarray(center)
    return {v:p[v-1] for v in K.adj}


def edges(ax,K,a,core=True):
    for u,N in K.adj.items():
        for v in N:
            if v<=u: continue
            if v<=K.ring:
                seg(ax,a[u],a[v],TEAL,1.7)
            elif core:
                seg(ax,a[u],a[v],INK if u>K.ring else GRID,1.55 if u>K.ring else 1)
            else:
                seg(ax,a[u],a[v],FAINT,0.8,'--')


def start(K):
    fig,ax=axis(9.6,2.75,.82)
    for j,ring in enumerate(['010101','010121','0101212303']):
        x=1.53+3.27*j
        a=layout(K,(x,1.51),1.07,math.pi/3)
        if j==2:
            assert all(ring[v-1]!=ring[u-1] for v in K.adj for u in K.adj[v])
        else:
            assert count(K,tuple(map(int,ring)))==j
        edges(ax,K,a,j==2)
        for v,p in a.items():
            if v>len(ring):
                node(ax,p,None,'#F8FCFC',stroke=FAINT,r=.061,width=1)
            else:
                z=int(ring[v-1])
                node(ax,p,z,P[z],TC[z],WHITE,r=.151,size=10.2,em=(v==5 and j==1))
        label(ax,(x,.115),['Keine Fortsetzung','Ein Kempe-Wechsel','Kern eingefärbt'][j],INK,9.6,True)
    for x in (3.165,6.435):
        ax.annotate('',(x+.27,1.51),(x-.27,1.51),arrowprops=dict(arrowstyle='-|>',lw=1.3,
                                                               color=MUTED,mutation_scale=12))
    store(fig,'einstieg')


def cores(a,b):
    fig,ax=axis(9.4,2.93,.86)
    for K,x in ((a,2.33),(b,7.07)):
        p=layout(K,(x,1.6),1.14)
        edges(ax,K,p)
        for v,w in p.items():
            if v<=K.ring: node(ax,w,v,SOFT,TEAL,TEAL,r=.138,size=9)
            else: node(ax,w,v,INK if v!=10 or K.number==1 else ACC,WHITE,WHITE,r=.151,size=8.6)
        label(ax,(x,.12),f'Nr. {K.number}   ·   Ring {K.ring}',INK,9.8,True)
    store(fig,'kerne')


def pairings():
    fig,ax=axis(9.4,1.81,.82)
    word='123213'
    for x,pairs in ((.39,[(0,1),(3,4)]),(5.18,[(0,4),(1,3)])):
        step=.675
        def xx(i):return x+step*i
        seg(ax,(xx(0)-.24,.59),(xx(5)+.25,.59),GRID,.9)
        for i,ch in enumerate(word):
            c=INK if ch!='3' else MUTED
            node(ax,(xx(i),.59),ch,WHITE if ch=='3' else SOFT,c,
                 GRID if ch=='3' else TEAL,r=.145,size=10)
        for i,j in pairs:
            h=.59+.5+.18*(j-i)
            diff=xx(j)-xx(i)
            ax.add_patch(PathPatch(Curve([(xx(i),.62),(xx(i),h),(xx(j),h),(xx(j),.62)],
                                [Curve.MOVETO]+[Curve.CURVE4]*3),lw=1.7,ec=TEAL,fc='none'))
        label(ax,(xx(2.5),.125),'   '.join(f'({i+1}, {j+1})' for i,j in pairs),INK,9.6,True)
    store(fig,'paarung')


def wheel():
    fig,ax=axis(9.4,2.85,.85)
    center=(4.7,.205)
    s={i:(4.7+1.82*i,1.23-.103*i*i) for i in range(-2,3)}
    h={i:(4.7+1.82*(i+.5),2.29-.116*(i+.5)**2) for i in range(-2,2)}
    fans={-1:[],0:[(4.32,2.64),(5.08,2.64)],1:[(6.52,2.51)]}
    for i,q in s.items():
        seg(ax,center,q,INK,1.35)
        if i<2:
            seg(ax,q,s[i+1],TEAL)
            seg(ax,q,h[i],GRID)
            seg(ax,s[i+1],h[i],GRID)
        node(ax,q,None,WHITE,TEAL,TEAL,r=.187)
        label(ax,q,rf'$s_{{{i}}}$',TEAL,10.5)
    for i,q in h.items():
        node(ax,q,None,SOFT,TEAL,TEAL,r=.169)
        label(ax,q,rf'$h_{{{i}}}$',TEAL,10)
    node(ax,center,'v',INK,WHITE,INK,r=.164,size=10)
    for i,more in fans.items():
        path=[h[i-1]]+more+[h[i]]
        for q in more:
            node(ax,q,None,ACC,stroke=WHITE,r=.092)
            seg(ax,s[i],q,GRID,1.05)
        for a,b in zip(path,path[1:]):
            seg(ax,a,b,INK,1.25)
    for a,b in (((.22,.56),s[-2]),((9.18,.56),s[2]),((.48,1.54),h[-2]),((8.92,1.54),h[1])):
        seg(ax,a,b,GRID,1,'--')
    store(fig,'rad')


if __name__=='__main__':
    setup()
    confs=patches()
    start(confs[1])
    cores(confs[1],confs[7])
    wheel()
    pairings()
