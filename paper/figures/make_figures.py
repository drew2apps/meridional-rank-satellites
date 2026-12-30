# Draws the two figures of the paper. usage: python3 paper/figures/make_figures.py
# domains.pdf: (a) horoballs of a four-punctured sphere in the upper half-plane; (b) ping-pong discs for <x', y^3>
import os, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'pdf.fonttype':42})
GREY,EDGE='0.86','0.35'
def save(f,name): f.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),name),metadata={'CreationDate':None}); plt.close(f)
f,(a,b)=plt.subplots(1,2,figsize=(6.2,1.85),gridspec_kw={'width_ratios':[1.0,1.08]})
# (a) every horoball is drawn with its true diameter D_i = l d_{i-1} d_i / L
d=[1.4,2.4,1.6]; L=sum(d); l=1.3; p=[0.0,d[0],d[0]+d[1],L]; H=2.55
a.axhline(0,color='k',lw=.8); a.axhline(1,color=EDGE,lw=.8,ls='--')
t=np.linspace(0,np.pi,100)
for k,x in enumerate(p):
    i=k%3; D=l*d[i-1]*d[i]/L; assert D<=1
    a.add_patch(Circle((x,D/2),D/2,fc=GREY,ec=EDGE,lw=.8)); a.plot([x,x],[0,H],color='k',lw=.9)
    a.text(x,-.12,r'$p_%d$'%(i+1)+(r'$+L$' if k==3 else ''),ha='center',va='top'); a.text(x,H+.05,r'$e_%d$'%(i+1),ha='center',va='bottom')
for k in range(3):
    u,v=p[k],p[k+1]; a.plot((u+v)/2+(v-u)/2*np.cos(t),(v-u)/2*np.sin(t),color='k',lw=.9)
    a.annotate('',(u+.03,1.7),(v-.03,1.7),arrowprops=dict(arrowstyle='<->',lw=.6,shrinkA=0,shrinkB=0)); a.text((u+v)/2,1.76,r'$d_%d$'%(k+1),ha='center',va='bottom')
a.text(L+.62,1.05,'1',ha='left',va='bottom',fontsize=8)
a.set_xlim(-.75,L+.95); a.set_ylim(-.6,3.0); a.set_aspect('equal'); a.set_title('(a)',loc='left',fontsize=9); a.axis('off')
# (b)
for x in(-3,0,3): b.add_patch(Circle((x,0),1,fc=GREY,ec=EDGE,lw=.8))
b.add_patch(Circle((0,0),1/3,fc='white',ec='k',lw=.9,ls='--')); b.plot([0],[0],'ko',ms=2)
b.annotate('',(2.6,1.1),(.4,1.1),arrowprops=dict(arrowstyle='->',lw=.8,connectionstyle='arc3,rad=-.25')); b.text(1.5,1.5,r'$y^3$',ha='center',va='bottom')
b.annotate('',(-2.6,1.1),(-.4,1.1),arrowprops=dict(arrowstyle='->',lw=.8,connectionstyle='arc3,rad=.25')); b.text(-1.5,1.5,r'$y^{-3}$',ha='center',va='bottom')
b.text(0,.62,r'$D$',ha='center',va='center'); b.text(3,0,r'$y^3D$',ha='center',va='center'); b.text(-3,0,r'$y^{-3}D$',ha='center',va='center')
b.annotate(r"$x'^n(D^*)$",(.17,-.29),(1.5,-1.35),ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.6))
for x in(-4.35,4.35): b.text(x,0,r'$\cdots$',ha='center',va='center')
b.set_xlim(-4.65,4.65); b.set_ylim(-1.75,2.35); b.set_aspect('equal'); b.set_title('(b)',loc='left',fontsize=9); b.axis('off')
f.subplots_adjust(left=.01,right=.99,top=.92,bottom=.01,wspace=.06); save(f,'domains.pdf')

# layer.pdf: (a) the once-punctured torus T_i, a square with opposite sides identified; (b) a vertical section of the layer N_i
from matplotlib.patches import Rectangle, Wedge
f,(a,b)=plt.subplots(1,2,figsize=(4.95,1.85),gridspec_kw={'width_ratios':[1.0,1.75]})
r,w=.17,.1
a.add_patch(Rectangle((0,0),1,w,fc=GREY,ec='none')); a.add_patch(Rectangle((0,1-w),1,w,fc=GREY,ec='none'))
for k,(x,y) in enumerate([(0,0),(1,0),(1,1),(0,1)]):
    a.add_patch(Wedge((x,y),r+.09,90*k,90*k+90,fc=GREY,ec='none')); a.add_patch(Wedge((x,y),r,90*k,90*k+90,fc='white',ec='white',lw=1.2))
    a.add_patch(matplotlib.patches.Arc((x,y),2*r,2*r,theta1=90*k,theta2=90*k+90,color='k',lw=.9))
for x in (0,1): a.plot([x,x],[r,1-r],color=EDGE,lw=.8)
for y in (0,1): a.plot([r,1-r],[y,y],color='k',lw=1.6)
a.plot([0,1],[.5,.5],color='k',lw=.9,ls='--'); a.text(.5,.53,r'$a_i$',ha='center',va='bottom'); a.text(.5,-.03,r'$\beta_i$',ha='center',va='top')
a.text(.5,w+.02,r'$B_i$',ha='center',va='bottom',fontsize=8); a.text(-.02,.02,r'$\partial T_i$',ha='right',va='center',fontsize=8)
a.set_xlim(-.22,1.12); a.set_ylim(-.16,1.08); a.set_aspect('equal'); a.set_title('(a)',loc='left',fontsize=9); a.axis('off')
W=2.4
for x in (0,W-.5):
    b.add_patch(Rectangle((x,0),.5,1,fc=GREY,ec='none'))
    for y in (.2,.4,.6,.8): b.plot([x,x+.5],[y,y],color='0.6',lw=.5)
b.plot([0,W],[0,0],color='k',lw=1.1); b.plot([0,W],[1,1],color='k',lw=1.1)
for x in (.5,W-.5): b.plot([x,x],[0,1],color=EDGE,lw=.8)
for x in (0,W): b.plot([x,x],[0,1],color='k',lw=1.6)
b.plot([W/2]*3,[0,.5,1],'ko',ms=2.5); b.text(W/2,-.05,r'$a_i^-$',ha='center',va='top'); b.text(W/2,1.05,r'$a_i^+$',ha='center',va='bottom')
b.text(W/2+.06,.5,r'$\kappa_i$',ha='left',va='center'); b.text(.78,.5,r'$V_i$',ha='center',va='center')
b.text(-.04,.5,r'$D_i$',ha='right',va='center'); b.text(W+.04,.5,r'$D_i$',ha='left',va='center')
b.text(.25,-.05,r'$B_i\times[0,1]$',ha='center',va='top',fontsize=8)
b.text(W+.04,0,r'$R_-=T_i$',ha='left',va='center',fontsize=8); b.text(W+.04,1,r'$R_+=T_{i+1}$',ha='left',va='center',fontsize=8)
b.set_xlim(-.3,W+.75); b.set_ylim(-.24,1.24); b.set_aspect('equal'); b.set_title('(b)',loc='left',fontsize=9); b.axis('off')
f.subplots_adjust(left=.01,right=.99,top=.9,bottom=.01,wspace=.04); save(f,'layer.pdf')
