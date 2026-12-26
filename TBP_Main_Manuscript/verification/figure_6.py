"""Make Figure 6 in a fresh folder. Uses the master palette and P5 tables."""
import os
os.environ.setdefault("MPLBACKEND","Agg")
from TBP_Legacy_Restored import *
import csv, argparse
root=Path(__file__).resolve().parents[1]
def data(k):
    with (root/'data/P5/results'/(k+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))
def main(dest):
    dest.mkdir(parents=True,exist_ok=False)
    t={row['end']:row for row in data('link') if float(row['step'])==1e-11}
    assert set(t)==set('DN')
    with mpl.rc_context(STYLE):
        f,a=page('A retained excitation  |  from phase to energy',
            'First C harmonic     •     equal path impedances     •     full contact followed by equal final weights',height=460)
        text(a,23,80,'A    Force balance',11.7,PURPLE,True,'left')
        text(a,384,80,'B    Leakage from a length error',11.7,PURPLE,True,'left')
        line(a,358,75,358,267)
        text(a,103,109,'Open path',10,MUTED)
        text(a,265,109,'Returning path',10,MUTED)
        line(a,32,165,332,165,MUTED,1)
        line(a,332,124,332,206,INK,2.3)
        x=np.linspace(0,1,251)
        for i in range(1,14):
            a.plot(142+x*190,165-3*i*np.sin(pi*x),lw=.55,c=CM(.18+.75*i/13),alpha=.80)
            a.plot(142+x*190,165+3*i*np.sin(pi*x),lw=.55,c=CM(.18+.75*i/13),alpha=.80)
        a.scatter([142],[165],s=48,c=PURPLE,zorder=9)
        a.add_patch(FancyArrowPatch((127,165),(70,165),arrowstyle='-|>',color=TEAL,lw=2.1,mutation_scale=12))
        a.add_patch(FancyArrowPatch((157,165),(214,165),arrowstyle='-|>',color=MAGENTA,lw=2.1,mutation_scale=12))
        text(a,99,147,r'$\ell y$',11.8,TEAL,True)
        text(a,183,120,r'$g_r\psi_x(0)$',11,MAGENTA,True)
        text(a,142,188,r'$q=0$',11,PURPLE)
        text(a,178,232,r'$\ell y+g_r\psi_x(0)=0$     at     $w_*L=\pi$',12,INK)
        text(a,178,254,'A stationary junction supports a standing wave.',10,MUTED)
        ax=f.add_axes([440/720,(460-226)/460,245/720,125/460])
        ax.set_xscale('log');ax.set_yscale('log')
        xx=np.geomspace(5e-12,2e-3,200)
        ax.plot(xx,pi/8*xx**2,c=TEAL,lw=1.6)
        for sign,col,mark in [(1,MAGENTA,'o'),(-1,GOLD,'+')]:
            sel=[r for r in data('poles') if r['sector']=='C' and r['end']=='D' and r['kind']=='length' and r['contact']=='equal' and float(r['change'])*sign>0]
            assert len(sel)==4
            ax.scatter([abs(float(r['change']))for r in sel],[float(r['loss']) for r in sel],marker=mark,color=col,s=58 if sign==1 else 25,zorder=8)
        ax.set_xticks([1e-11,1e-8,1e-5,1e-3]);ax.set_yticks([1e-22,1e-17,1e-12,1e-7])
        ax.set_ylim(2e-24,5e-6)
        ax.grid(visible=True,which='major',color=GRID,lw=.45);ax.set_axisbelow(True)
        ax.spines[['top','right']].set_visible(False)
        ax.spines[['left','bottom']].set_color(MUTED);ax.tick_params(labelsize=9,colors=INK)
        ax.text(.06,.8,r'$\Gamma/w_* \simeq (\pi/8)\,\delta^2$',color=TEAL,transform=ax.transAxes,fontsize=11)
        ax.set_ylabel(r'$\Gamma/w_*$',size=11,color=INK,labelpad=1)
        text(a,560,260,r'Relative length error  $|\delta|$',10,MUTED)
        line(a,20,276,700,276)
        text(a,23,296,'C    Two frequency slopes predict the transfer',11.7,PURPLE,True,'left')
        for x,title in [(25,'End'),(217,r'$m_i$'),(321,r'$m_f$'),(445,'From slopes'),(570,'Pulse flux'),(687,'Lattice')]:
            text(a,x,322,title,10,INK,True,'left' if x==25 else 'right')
        for j,wall in enumerate('DN'):
            u=t[wall]; y=345+24*j
            if j==0:a.add_patch(Rectangle((20,y-10),680,21,facecolor=PAPER,edgecolor='none'))
            text(a,25,y,['Fixed','Free'][j],10.5,PURPLE,True,'left')
            for x,key,col in [(217,'mu_i',INK),(321,'mu_f',INK),(445,'pred_T',TEAL),(570,'flux_ratio',INK),(687,'mesh_ratio_192',INK)]:
                text(a,x,y,f"{float(u[key]):.8f}",10.7,col,key=='pred_T','right')
        text(a,23,401,'Transfer refers to the initial bulk energy at the switch or to the initial local occupation.',10,MUTED,False,'left')
        footer(a,440,r'Reduced units     |     $s=\kappa=1$     |     $M=192$ return intervals     |     The profile in A is schematic.')
        for ext in ('pdf','png'):
            kw=dict(metadata={'Title':'TBP | From phase to energy','CreationDate':None,'ModDate':None}) if ext=='pdf' else {}
            f.savefig(dest/('Figure_6_Phase_and_Transfer.'+ext),dpi=600,**kw)
        plt.close(f)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('new_directory',type=Path)
    main(p.parse_args().new_directory)
