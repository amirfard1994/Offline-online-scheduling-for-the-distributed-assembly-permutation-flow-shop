from figstyle import *
from matplotlib.patches import FancyBboxPatch,Polygon
fig,ax=plt.subplots(figsize=(5.65,5.35)); ax.set_xlim(0,100); ax.set_ylim(0,95); ax.axis('off'); K='#444444'
def box(cx,cy,w,h,t,fc='white',ec=K): ax.add_patch(FancyBboxPatch((cx-w/2,cy-h/2),w,h,boxstyle='round,pad=0,rounding_size=1',fc=fc,ec=ec,lw=.8)); ax.text(cx,cy,t,ha='center',va='center',fontsize=7.4,linespacing=1.25)
def dia(cx,cy,w,h,t): ax.add_patch(Polygon([(cx-w/2,cy),(cx,cy+h/2),(cx+w/2,cy),(cx,cy-h/2)],fc='#FDF5E8',ec='#B87500',lw=.8)); ax.text(cx,cy,t,ha='center',va='center',fontsize=7.4,linespacing=1.15)
def arr(*p,c=K):
    for a,b in zip(p[:-2],p[1:-1]): ax.plot(*zip(a,b),color=c,lw=.9,solid_capstyle='butt')
    ax.annotate('',xy=p[-1],xytext=p[-2],arrowprops=dict(arrowstyle='-|>',lw=.9,color=c,shrinkA=0,shrinkB=0,mutation_scale=8))
B='#CFE2F3'
box(24,89,44,9,'Step 1. State: frozen decisions, availability\ntimes, admissible mode vectors'); box(76,89,44,9,'Step 2. Initial solution $x_0$ and Q-table\n(constructive or right-shift schedule)')
arr((46,89),(54,89)); arr((76,84.5),(76,80),(50,80),(50,77.6))
dia(50,71,32,13,'Time limit\nreached?')
arr((66,71),(82.5,71)); ax.text(73,72.3,'yes',ha='center',fontsize=7.4); box(91,71,17,11,'Return the\nbest solution\nand Q-table')
arr((50,64.5),(50,59.5)); ax.text(51.2,62,'no',fontsize=7.4,va='center')
box(50,55,60,9,'Step 3. Observe the search state $\\sigma$ and draw a\nremoval–insertion pair $a=(R_i,I_j)$ from the softmax policy',fc=B)
box(50,42.5,60,8,'Step 4. Remove $q$ components with $R_i$ (Algorithm 2)'); box(50,31,60,8,'Step 5. Reinsert them with $I_j$ (Algorithm 3)')
box(50,19.5,60,8,'Step 6. Evaluate: flow-shops, shipments, assembly; accept or\nreject; update the current and the best solution')
box(50,7.5,60,9,'Step 7. Compute the time-scaled reward and update $Q(\\sigma,a)$;\nlower the temperature',fc=B)
for a,b in ((50.5,46.5),(38.5,35),(27,23.5),(15.5,12)): arr((50,a),(50,b))
arr((20,7.5),(9,7.5),(9,71),(34,71)); ax.text(7,40,'next iteration',rotation=90,ha='center',va='center',fontsize=7.4)
fig.savefig(FIG+'flowchart.pdf',bbox_inches='tight',pad_inches=.02); fig.savefig('/tmp/flow.png',dpi=200,bbox_inches='tight',pad_inches=.02)
