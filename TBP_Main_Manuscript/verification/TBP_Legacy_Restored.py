# -*- coding: utf-8 -*-
"""TBP | Figures 1–5 — legacy visual restoration. Run this file with Python 3 or paste it into Colab.
Dependencies: numpy and matplotlib. No external data, TeX, or images are needed.
Use python TBP_Legacy_Restored.py --check to run the algebraic checks without plotting.
All displayed dimensional values use Lambda_EW = 1 GeV. Internal energies are MeV.
"""
# %% 1
from fractions import Fraction as F
from math import e, pi, exp, sqrt, log10, isclose
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle, Polygon
from matplotlib.lines import Line2D

NAMES = (
    "Figure_1_TBP_Omni_Matrix.pdf",
    "Figure_2_Topological_Bifurcation.pdf",
    "Figure_3_Heaviside_Action_Manifold.pdf",
    "Figure_4_Grand_Unified_Fermion_Matrix.pdf",
    "Figure_5_Cosmic_Budget_Lattice.pdf",
)
D, BULK = 6, 4
N = D**2
MU = 2*N + BULK**2
CHI = (D + BULK)**2
H = F(1, MU*D)
LAM = F(MU, D)**2
ACTIVE = F(N//2-1, N//2)
STRONG = ACTIVE/8
LQ = H/STRONG
V = F(N, (D + BULK)**3)
VG = V + (1+H)/CHI
A_IDEAL = MU + N + 1 + 2*D + V
A_OBS = 137.035999177  # CODATA 2022, external input for the local branch
SLOTS = (BULK, D*BULK, MU-BULK-D*BULK)
OM0, DM0 = [F(k, MU)*ACTIVE for k in SLOTS[:2]]
RAW = (OM0, DM0, 1-OM0-DM0, F(0))
OM, DM = [q*(1+V) for q in RAW[:2]]
PROJECTED = (OM, DM, 1-OM-DM-H, H)

def spectrum(A=A_OBS, ew_gev=1.0):
    """Eqs. (34)–(56), (74). nu is a local vertex energy in eV."""
    if A <= 0 or ew_gev <= 0:
        raise ValueError("A and Lambda_EW must be positive.")
    A, h, lam = map(float, (A, H, LAM))
    ew = 1000.0*ew_gev
    lc = ew/(D+BULK)**3
    S = lam*lc/CHI
    n = np.arange(1, 4, dtype=float)
    omega = np.array([2*pi, 2*N, (BULK*D)**2])
    C = np.array([2*D/A, D+pi, 3.*N])
    delta = h*(omega-n/A)
    charged = (n*e*S-delta*lc)*C
    nu = delta*lc*1e6/lam**2
    dq = S*float(LQ)
    r = lam*ew
    bare = np.array([S, S**2/lc, (MU+D)*lc, r/(2*D+1)**2,
                     CHI*ew/(D*BULK), r-(N+D)*ew])
    quarks = bare+np.arange(1, 7)*dq
    core = r*float(LQ)
    p1 = core*e/sqrt(CHI) + CHI*h*lc
    proton = p1 - (CHI*h)**2*lc/N
    z = (MU+pi+BULK/MU)*ew
    w = z*sqrt(7/9) - ew/24 + ew/20736
    higgs = (MU+N+1+2/9)*ew
    c, joule_per_ev = 299792458., 1.602176634e-19
    hbar = 6.62607015e-34/(2*pi)
    kg_per_mev = joule_per_ev*1e6/c**2
    planck_kg = exp(MU/2)*ew*kg_per_mev
    G = hbar*c/planck_kg**2*float((1+VG)/ACTIVE)
    gp = G*(proton*kg_per_mev)**2/(hbar*c)
    return dict(A=A, ew=ew, lc=lc, S=S, C=C, delta=delta, charged=charged,
                nu=nu, quarks=quarks, dq=dq, core=core, p1=p1, proton=proton,
                r=r, bosons=np.array([z,w,higgs]), G=G, gp=gp)

def weights(x):
    """Timelike local transfer, x = M/Rcrit. The bulk branch excludes x = 1."""
    x = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(x) & (x >= 0)):
        raise ValueError("A finite, nonnegative mass ratio is required.")
    bulk = (x < 1.).astype(int)
    return bulk, 1-bulk

def check_rayleigh():
    """Check Eq. (17) on generic modes in units of the coherence length.

    The implicit midpoint update has an exact discrete work balance.
    Frequencies and time steps here are numerical test cases, not data.
    """
    gamma = float(H - H**2/N)
    if gamma <= 0:
        raise ArithmeticError("non-positive damping")
    for v0 in (-1., 1.):
        # One constant mode, one overdamped, one critical and one oscillating.
        k = np.array([0., gamma**2/16, gamma**2/4, 1.])
        q = np.zeros_like(k)
        vel = np.full_like(k,v0)
        dt = .25
        for _ in range(120):
            vm = (vel-.5*dt*k*q)/(1+.5*gamma*dt+.25*dt**2*k)
            newq, newv = q+dt*vm, 2*vm-vel
            loss = .5*(vel**2+k*q**2-newv**2-k*newq**2)
            np.testing.assert_allclose(loss,dt*gamma*vm**2,atol=2e-15,rtol=1e-12)
            q,vel = newq,newv
        np.testing.assert_allclose(q[0]+vel[0]/gamma,v0/gamma,rtol=1.e-13)
        # Independent check for the free mode over one damping time.
        err = []
        for steps in (32,64,128):
            z = 1/(2*steps)
            vf = v0*((1-z)/(1+z))**steps
            err.append(abs(vf-v0*exp(-1.)))
        if min(err[0]/err[1],err[1]/err[2]) < 3.98:
            raise ArithmeticError("midpoint convergence")

def check_assignments():
    """Conditional consequences. Neither annual clock data nor a detector fit enters."""
    np.testing.assert_allclose((3/pi+1/352)*1000,957.77057,atol=5e-6,rtol=0)
    np.testing.assert_allclose(float((OM+DM)/H-1),163.38,atol=.005,rtol=0)
    if F(1,1)/24**2/N != F(1,20736):
        raise ArithmeticError("W return")
    a = float(A_IDEAL)
    np.testing.assert_allclose((a-A_OBS),8.23e-7,atol=3e-14,rtol=0)
    np.testing.assert_allclose(1.65e-10/A_OBS,1.20e-12,atol=.005e-12,rtol=0)
    # Restricting a vector penalty to one shared variable moves its minimum.
    centers = spectrum()["C"]
    for i in range(1,8):
        on = np.array([(i>>j)&1 for j in range(3)],dtype=bool)
        shared = centers[on].mean()
        derivative = 2*np.sum(shared-centers[on])
        if abs(derivative) > 1.e-12:
            raise ArithmeticError("active stationary point")
        if np.count_nonzero(on)>1 and np.sum((shared-centers[on])**2)<=0:
            raise ArithmeticError("multiple centers")



def verify(verbose=True):
    """Internal identities and regression tests, without fitting data."""
    check_rayleigh()
    check_assignments()
    def require(condition, label):
        if not condition:
            raise ArithmeticError(label)
    def close(a, b, tol=3e-13):
        np.testing.assert_allclose(a, b, rtol=tol, atol=0)
    require(N == 36 and MU == sum(SLOTS) == 88, "capacity")
    require(H == F(1,528) and LAM == F(1936,9) and H**2*LAM == F(1,D**4), "gate")
    require(A_IDEAL == F(137036,1000) and STRONG == F(17,144), "anchors")
    require(LQ == F(3,187) and LAM*LQ == F(176,51), "core")
    require(RAW[:3] == (F(17,396),F(102,396),F(277,396)), "raw budget")
    require(sum(PROJECTED) == sum(RAW) == 1 and DM/OM == D, "closure")
    left, right = weights([np.nextafter(1.,0.), 1., np.nextafter(1.,2.)])
    np.testing.assert_array_equal(left, [1,0,0])
    np.testing.assert_array_equal(left+right, [1,1,1])
    for a in (A_IDEAL, A_OBS):
        v, scaled = spectrum(a), spectrum(a, 1.7)
        close(v["charged"]/v["C"]+float(LAM)**2*v["nu"]*1e-6,
              np.arange(1,4)*e*v["S"])
        for key in ("charged","nu","quarks","proton","r","bosons"):
            close(scaled[key], 1.7*v[key])
        # Eq. (35) gives the same offset for both charged mass coefficients
        # after dividing by n*C_n. The difference removes e*S and L1*Lc.
        for case in (v,scaled):
            m, c = case["charged"], case["C"]
            observed_combination = (m[1]/(2*c[1])-m[2]/(3*c[2]))/case["proton"]
            coefficient = float(F(13,44))/(case["proton"]/case["lc"])
            close(observed_combination,coefficient)
        close(v["gp"], scaled["gp"])
        close(v["gp"], float((1+VG)/ACTIVE)*exp(-MU)*(v["proton"]/v["ew"])**2)
        ratios = np.array([v["charged"][1], v["proton"]])/v["charged"][0]
        # External numbers enter only here as comparators, never in a fit.
        residuals = 1e6*(ratios/np.array([206.7682827,1836.152673426])-1)
        require(residuals[0] > 0 > residuals[1], "sign of mass-ratio residuals")
        if verbose:
            tag = "ideal" if a == A_IDEAL else "local"
            print(f"{tag:5s} | A = {float(a):.9f} | mu/e, p/e = {ratios}")
            print("        residuals (ppm)", np.round(residuals, 3))
    # Check the printed digits of the nominal local table.
    local = spectrum()
    for name, numbers in (("charged",[.510999165,105.661421,1776.719999]),
                          ("quarks",[2.185621,4.696299,94.103529,1272.984851,
                                     4166.839216,173111.318]),
                          ("nu",[.256871,2.946353,23.574710]),
                          ("bosons",[91187.047,80377.798,125222.222])):
        vals = local[name]/1000 if name == "bosons" else local[name].copy()
        expvals = np.array(numbers,dtype=float)
        if name == "bosons":
            expvals /= 1000
        if name == "quarks":
            vals[-1] /= 1000
            expvals[-1] /= 1000
        np.testing.assert_allclose(vals,expvals,atol=5.01e-7,rtol=0)
    np.testing.assert_allclose(local["charged"][0],.510999165,rtol=0,atol=5.01e-10)
    close(local["G"], 6.671256e-11, 9e-8)
    close(local["proton"], 938.262127, 6e-10)
    # Equality after elimination and the physical positivity condition are distinct.
    # Only the rest-energy comparison below uses CODATA values as arguments.
    pi_p = local["proton"]/local["lc"]
    coeff = float(F(13,44))/pi_p
    c2,c3 = local["C"][1:]
    tau_eq = 3*c3*(105.6583755/(2*c2)-coeff*938.27208943)
    np.testing.assert_allclose(tau_eq,1776.6650,atol=5e-5,rtol=0)
    r_cod = .1126095262   # CODATA 2022 tabulated muon / proton mass ratio
    b = e*float(LAM)/CHI-36*float(H)
    bound = 2*c2*b/pi_p
    x_inv = (pi_p*r_cod/(2*c2)-b)/float(H)
    require(bound > r_cod and x_inv < 0, "expected positivity obstruction")
    np.testing.assert_allclose(bound,.11261369874,rtol=0,atol=5.e-12)
    if verbose:
        print(f"Allowed muon/proton ratio > {bound:.11f} | CODATA {r_cod:.10f}")
        print(f"Formal coupling x = 1/A = {x_inv:.7f} (inadmissible)")
        print(f"Tau, equality only, outside the physical domain (MeV) {tau_eq:.6f}")
        print("Nominal local tau in MeV", round(local["charged"][2],6))
        print("Projected shares (%)", [round(100*float(f),5) for f in PROJECTED])
        print("OK | Rayleigh balance, counts, threshold, mass formulas, scale changes, G and closure")
    return local


# %% 2 — Visualization only. Physical calculations above are unchanged.
from matplotlib.colors import LinearSegmentedColormap, LightSource
from matplotlib.patches import FancyBboxPatch
from mpl_toolkits.mplot3d.art3d import Line3DCollection

DPI=600
INK,MUTED,GRID='#252039','#655D75','#DDD8E5'
PURPLE,MAGENTA,ORANGE,GOLD='#48216D','#BF3E83','#F28E44','#F7C74B'
CYAN,TEAL,RED='#169FCD','#07849B','#D94F67'
WHITE,PAPER='#FFFFFF','#F9F7FA'
CM=LinearSegmentedColormap.from_list('TBP_legacy',['#221139','#45216F','#812E82','#BD3F83','#E66B60','#F5B24F','#FFDE75'])
STYLE={'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','text.usetex':False,'pdf.fonttype':42,'ps.fonttype':42,'figure.facecolor':WHITE,'savefig.facecolor':WHITE,'figure.dpi':150,'savefig.dpi':DPI}
W,HH=720,420
def page(title,subtitle,height=HH):
    fig=plt.figure(figsize=(W/72,height/72),dpi=150)
    ax=fig.add_axes([0,0,1,1],zorder=5)
    ax.set(xlim=(0,W),ylim=(height,0)); ax.axis('off'); ax.patch.set_visible(False)
    text(ax,W/2,25,title,17,INK,True)
    text(ax,W/2,45,subtitle,10.6,MUTED)
    line(ax,20,59,W-20,59)
    return fig,ax
def text(ax,x,y,s,size=11,c=INK,bold=False,ha='center',**kw):
    return ax.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal',ha=ha,va='center',**kw)
def line(ax,x0,y0,x1,y1,c=GRID,lw=.8,ls='-',**kw):
    ax.plot([x0,x1],[y0,y1],color=c,lw=lw,ls=ls,solid_capstyle='round',**kw)
def card(ax,x,y,w,h,title,lines,c=PURPLE,fs=11):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=5',fc=WHITE,ec=GRID,lw=.9,zorder=6))
    line(ax,x+10,y+8,x+10,y+h-8,c,2.6,zorder=7)
    text(ax,x+19,y+15,title,10.7,c,True,'left',zorder=8)
    for j,s in enumerate(lines):
        text(ax,x+19,y+35+j*18,s,fs,INK,False,'left',zorder=8)
def footer(ax,y,s):
    line(ax,20,y-11,W-20,y-11)
    text(ax,W/2,y,s,9.5,MUTED)
def axis3(fig,box,height=HH,elev=24,azim=-58,lim=((-1.3,1.3),(-1.3,1.3),(0,3)),aspect=(1,1,1)):
    x,y,w,h=box
    a=fig.add_axes([x/W,1-(y+h)/height,w/W,h/height],projection='3d',zorder=1)
    a.set_axis_off(); a.set_facecolor('none'); a.patch.set_visible(False)
    a.set_xlim(*lim[0]); a.set_ylim(*lim[1]); a.set_zlim(*lim[2])
    a.set_box_aspect(aspect); a.view_init(elev=elev,azim=azim); a.set_proj_type('ortho')
    return a
def ring(a,r,z,c=PURPLE,lw=1,alpha=1,ls='-'):
    t=np.linspace(0,2*pi,240)
    a.plot(r*np.cos(t),r*np.sin(t),np.full_like(t,z),c=c,lw=lw,alpha=alpha,ls=ls)
def threads(a,coords,low,high,c=CYAN,alpha=.27,lw=.55):
    seg=[[(x,y,low),(x,y,high)] for x,y in coords]
    a.add_collection3d(Line3DCollection(seg,colors=c,linewidths=lw,alpha=alpha))
def surface(a,x,y,z,alpha=1):
    v=(z-np.nanmin(z))/max(np.nanmax(z)-np.nanmin(z),1e-12)
    colors=CM(v)
    colors[...,:3]=.62*colors[...,:3]+.38*LightSource(azdeg=315,altdeg=45).shade_rgb(colors[...,:3],z,vert_exag=.45)
    a.plot_surface(x,y,z,facecolors=colors,rstride=1,cstride=1,linewidth=0,antialiased=True,shade=False,alpha=alpha,rasterized=True)
def figure_1():
    fig,ax=page('TBP Omni-Matrix | geometric architecture','Genealogy, matrix capacity and dimensionless sector prescriptions')
    a=axis3(fig,(199,65,322,282),lim=((-1.2,1.2),(-1.2,1.2),(-.1,2.8)),aspect=(1,1,1.13),elev=22)
    z=np.linspace(.18,2.57,27)
    t=np.linspace(0,2*pi,180)
    for j,h in enumerate(z):
        r=.19+.83*((h-z[0])/(z[-1]-z[0]))**.72
        ring(a,r,h,CM(.16+.8*j/(len(z)-1)),1.4)
        if j%3==0:
            a.scatter(r*np.cos(t[::30]),r*np.sin(t[::30]),h,s=8,c=[CM(.25+.7*j/(len(z)-1))],depthshade=False)
    ring(a,1.02,z[-1],RED,1.5)
    p=np.linspace(0,2*pi,36,endpoint=False)
    threads(a,zip(1.02*np.cos(p),1.02*np.sin(p)),0,z[-1],CYAN,.31,.55)
    r,phi=np.meshgrid(np.linspace(0,1.02,18),np.linspace(0,2*pi,80))
    a.plot_surface(r*np.cos(phi),r*np.sin(phi),np.zeros_like(r),color='#D5E5EC',alpha=.26,linewidth=0,shade=False)
    ring(a,1.02,0,'#B3B6CC',.8)
    for p0 in np.linspace(0,2*pi,6,endpoint=False):
        rr=.19+.83*((z-z[0])/(z[-1]-z[0]))**.72
        a.plot(rr*np.cos(p0+.45*z),rr*np.sin(p0+.45*z),z,c=MAGENTA,lw=.8,alpha=.8)
    card(ax,20,82,197,94,'SATURATION & FRICTION',[rf'$\lambda_{{\rm crit}}=({MU}/{D})^2={LAM.numerator}/{LAM.denominator}$',rf'$H_{{\rm lim}}=1/{H.denominator}$',rf'$R_{{\rm crit}}={float(LAM):.3f}\,\mathrm{{GeV}}$'],PURPLE)
    card(ax,20,188,197,77,'SECTOR ASSIGNMENTS',[rf'$A_{{\rm ideal}}={float(A_IDEAL):.6f}$',rf'$\alpha_s={STRONG.numerator}/{STRONG.denominator}$'],MAGENTA)
    card(ax,503,82,197,94,'MATRIX CAPACITY',[rf'$N=d^2={N}$',rf'$\mu={N}+{BULK**2}+{N}={MU}$','Independent boundary arrays'],TEAL,10.4)
    card(ax,503,188,197,77,'DILUTION & ALLOCATION',[rf'$M_P/\Lambda_{{\rm EW}}=e^{{{MU//2}}}$',f'{SLOTS[0]} + {SLOTS[1]} + {SLOTS[2]} = {MU}'],ORANGE)
    text(ax,360,321,'Schematic phase-space architecture',9.6,MUTED)
    stages=[('Null state','$0$'),('Anchor','$1$'),('Duality',r'$0\leftrightarrow1$'),('Bulk',rf'$d_{{\rm bulk}}={BULK}$'),('Manifold',rf'$d={D}$')]
    for j,(title,s) in enumerate(stages):
        x=20+j*137
        ax.add_patch(FancyBboxPatch((x,340),132,43,boxstyle='round,pad=0,rounding_size=4',fc=PAPER,ec=GRID,lw=.7))
        text(ax,x+66,352,title,10.1,CM(.18+.12*j),True)
        text(ax,x+66,369,s,12)
        if j<4: text(ax,x+134.5,361.5,'›',13,MUTED)
    footer(ax,405,r'Energy input: $\Lambda_{\rm EW}=1\,\mathrm{GeV}$     |     $\Lambda_{\rm cond}=\Lambda_{\rm EW}/10^3$')
    return fig
def matrix_inset(ax,x,y,n,title):
    cell=13
    text(ax,x+n*cell/2,y-10,title,10.5,INK,True)
    for i in range(n):
        for j in range(n):
            c=PURPLE if i==j else (CYAN if j>i else ORANGE)
            ax.add_patch(Rectangle((x+j*cell,y+i*cell),cell,cell,fc=c,ec=WHITE,lw=.7))
    m=n*(n-1)//2
    text(ax,x+n*cell/2,y+n*cell+13,f'{n} + {m} + {m} = {n*n}',10.2,INK,True)
def figure_2():
    fig,ax=page('Topological bifurcation | 6D boundaries and 4D bulk','Independent array coordinates before constraints; surface geometry is schematic')
    a=axis3(fig,(50,61,390,330),lim=((-1.2,1.2),(-1.2,1.2),(-.1,3.1)),aspect=(1,1,1.22),elev=24)
    r,t=np.meshgrid(np.linspace(0,1,43),np.linspace(0,2*pi,104))
    for n,b,scale in [(D,.34,1.0),(BULK,1.42,.82),(D,2.5,1.0)]:
        x,y=scale*r*np.cos(t),scale*r*np.sin(t)
        zz=b+.14*np.cos(3.7*x)*np.sin(3.7*y)+.06*np.cos(5*r)
        surface(a,x,y,zz)
        p=np.linspace(0,2*pi,24,endpoint=False)
        if b<2: threads(a,zip(.79*np.cos(p),.79*np.sin(p)),b+.03,b+1.08,CYAN,.25,.6)
    for yy,title,n in [(91,'Right boundary',D),(205,'Common bulk',BULK),(313,'Left boundary',D)]:
        text(ax,22,yy,title,11,PURPLE,True,'left')
        text(ax,22,yy+16,rf'$\mathbb{{R}}^{n}\otimes\mathbb{{R}}^{n}$',11,MUTED,False,'left')
    line(ax,447,73,447,375)
    matrix_inset(ax,477,99,D,'Left')
    matrix_inset(ax,609,99,D,'Right')
    matrix_inset(ax,556,220,BULK,'Bulk')
    for x,c,lab in [(466,PURPLE,'Diagonal'),(545,CYAN,'Symmetric'),(624,ORANGE,'Antisymmetric')]:
        ax.add_patch(Rectangle((x,307),8,8,fc=c,ec='none'))
        text(ax,x+11,311,lab,8.2,INK,False,'left')
    text(ax,580,350,rf'$\mu={N}+{BULK**2}+{N}={MU}$',19,PURPLE,True)
    footer(ax,405,'Matrix grids carry the exact component counts; the 3D layers illustrate the architecture.')
    return fig
def figure_3():
    fig,ax=page('Heaviside action manifold | critical transfer','Schematic action surface and the exact complementary single-node gate')
    a=axis3(fig,(28,68,350,306),lim=((-1.3,1.3),(-1.3,1.3),(-.15,2.5)),aspect=(1,1,1.03),elev=25)
    r,t=np.meshgrid(np.linspace(0,1,54),np.linspace(0,2*pi,125))
    x,y=r*np.cos(t),r*np.sin(t)
    surface(a,x,y,.40+1.56*r*r)
    ring(a,1,1.96,RED,1.8)
    angles=np.linspace(0,2*pi,32,endpoint=False)
    threads(a,zip(np.cos(angles),np.sin(angles)),0,1.96,CYAN,.35,.65)
    a.plot_surface(x,y,np.zeros_like(x),color='#BEDDE6',alpha=.32,shade=False,linewidth=0)
    ring(a,1,0,TEAL,1.45)
    a.plot([0,1],[0,0],[0,0],c=TEAL,lw=1.5)
    text(ax,203,78,rf'$R_{{\rm crit}}={float(LAM):.3f}\,\mathrm{{GeV}}$',12.8,RED,True)
    text(ax,203,360,r'Euclidean section: $k_3=k_4=0$',10.5,TEAL,True)
    text(ax,203,377,r'$k_E^2\leq R_{\rm crit}^2$',12,INK)
    line(ax,378,75,378,383)
    x0,x1=423,691
    sx=lambda x:x0+(x1-x0)*x/2
    for j,(name,c,formula) in enumerate([('Bulk transfer',TEAL,r'$w_4=\Theta(1-x^2)$'),('Boundary leakage',MAGENTA,r'$w_2=1-w_4$')]):
        yy=126+j*116
        text(ax,400,yy-24,name,11.4,c,True,'left')
        text(ax,692,yy-24,formula,11.3,c,False,'right')
        sy=lambda val:yy+46*(1-val)
        for val in (0,1):
            line(ax,x0,sy(val),x1,sy(val))
            text(ax,x0-10,sy(val),str(val),10,MUTED)
        line(ax,x0,sy(1)-4,x0,sy(0)+4,MUTED)
        line(ax,sx(1),sy(1)-5,sx(1),sy(0)+5,MUTED,.8,'--')
        for lo,hi in [(0.,1.),(1.,2.)]:
            v=weights((lo+hi)/2)[j]
            line(ax,sx(lo),sy(v),sx(hi),sy(v),c,2.5)
            ax.scatter([sx(1)],[sy(v)],s=39,facecolors=c if v==weights(1.)[j] else WHITE,edgecolors=c,lw=1.5,zorder=9)
    for t in [0,.5,1,1.5,2]:
        text(ax,sx(t),304,f'{t:g}',10,MUTED,t==1)
    text(ax,557,326,r'$x=\mathcal{M}/R_{\rm crit}$',12)
    card(ax,402,344,291,41,'AT THE THRESHOLD',[],RED)
    text(ax,683,371,r'$x=1:\quad w_4=0,\quad w_2=1$',11.8,INK,True,'right',zorder=9)
    footer(ax,405,'Surface shape is illustrative; the step plots and endpoint markers encode the exact gate.')
    return fig
def figure_4():
    fig,ax=page('Grand unified fermion-interaction matrix','Schematic helical sectors with quantitative mass assignments from the local branch',height=480)
    v=spectrum()
    a=axis3(fig,(12,74,287,263),height=480,lim=((-1.25,1.25),(-1.25,1.25),(-.15,2.8)),aspect=(1,1,1.15),elev=19)
    t=np.linspace(0,4.8*pi,460)
    for c,phase in [(CYAN,0),(MAGENTA,2*pi/3),(GOLD,4*pi/3)]:
        z=.22+2.3*t/t[-1]; r=.30+.68*t/t[-1]
        a.plot(r*np.cos(t+phase),r*np.sin(t+phase),z,c=c,lw=2.1)
        for k in [90,240,410]:
            a.scatter(r[k]*np.cos(t[k]+phase),r[k]*np.sin(t[k]+phase),z[k],c=c,s=32,edgecolors=WHITE,lw=.7,depthshade=False)
    for rr,c in [(.45,GOLD),(.72,CYAN),(1,RED)]:
        ring(a,rr,.10,c,1.4,ls='--' if c==RED else '-')
    a.scatter(0,0,.12,s=115,c=GOLD,edgecolors=PURPLE,lw=1,depthshade=False)
    p=np.linspace(0,2*pi,18,endpoint=False)
    threads(a,zip(.99*np.cos(p),.99*np.sin(p)),.1,2.56,GRID,.19,.5)
    text(ax,156,318,f'Proton mass: {v["proton"]:.6f} MeV',10.7,PURPLE,True)
    card(ax,20,338,270,86,'SHARED FRICTION',[r'$\delta_n=H_{\rm lim}(\Omega_n-n/A)$',r'$m_n=C_n(neS-\delta_n\Lambda_{\rm cond})$',r'$E_{\nu_n}=\delta_n\Lambda_{\rm cond}/\lambda_{\rm crit}^2$'],PURPLE,10.7)
    line(ax,306,73,306,431)
    text(ax,320,85,'Mass assignments',11.7,INK,True,'left')
    text(ax,699,85,'Mass (MeV)',10.2,MUTED,False,'right')
    xp0,xp1=364,590
    px=lambda z:xp0+(log10(z)+1)*(xp1-xp0)/6.4
    for k in range(-1,6):
        xx=px(10.**k)
        line(ax,xx,101,xx,321,GRID,.65)
        text(ax,xx,334,rf'$10^{{{k}}}$',8.7,MUTED)
    rows=[(r'$e$',v['charged'][0],MAGENTA),(r'$\mu$',v['charged'][1],MAGENTA),(r'$\tau$',v['charged'][2],MAGENTA)]
    rows += [(q,z,CYAN) for q,z in zip('udscbt',v['quarks'])]
    rows += [('p',v['proton'],PURPLE)]
    rows += [(s,z,ORANGE) for s,z in zip(['Z','W','H'],v['bosons'])]
    for j,(lab,z,c) in enumerate(rows):
        yy=107+17.2*j
        text(ax,353,yy,lab,10.5,c,True,'right')
        line(ax,xp0,yy,px(z),yy,c,1)
        ax.scatter([px(z)],[yy],s=25,facecolor=c,edgecolors=WHITE,lw=.55,zorder=8)
        text(ax,699,yy,(f'{z:.6f}' if z<10000 else f'{z:.3f}'),9.5,INK,False,'right')
    text(ax,321,360,'Local vertex energies (eV)',11.2,MAGENTA,True,'left')
    for j,(lab,z) in enumerate(zip([r'$\nu_e$',r'$\nu_\mu$',r'$\nu_\tau$'],v['nu'])):
        xx=320+j*126
        text(ax,xx,383,lab,12,MAGENTA,True,'left')
        text(ax,xx,403,f'{z:.6f}',12,INK,True,'left')
    text(ax,512,422,r'$\Delta_{\rm QCD}=S L_{\rm QCD}$; proton includes Eq. (74)',9.8,MUTED)
    footer(ax,462,rf'$A=A_{{\rm obs}}={A_OBS:.9f}$     |     $\Lambda_{{\rm EW}}=1\,\mathrm{{GeV}}$     |     Helical paths are schematic.')
    return fig
def figure_5():
    displayed_sum = sum(round(100*float(q),5) for q in PROJECTED)
    exact_total = 100*float(sum(PROJECTED))
    fig,ax=page('Topological condensation lattice | cosmic budget',
                f'One epoch | projected sum shown: {displayed_sum:.5f}% (rounding to 5 decimals); exact total: {exact_total:g}%')
    a=axis3(fig,(10,66,405,292),lim=((-1.3,1.3),(-1.3,1.3),(-.05,2.65)),aspect=(1,1,1.05),elev=27)
    xy=np.linspace(-1.1,1.1,90)
    x,y=np.meshgrid(xy,xy)
    f=lambda x,y:2.25*np.exp(-3.6*(x*x+y*y))+.08
    z=f(x,y)
    surface(a,x,y,z)
    colors=[GOLD,CYAN,PURPLE]
    for j,(count,radius,c) in enumerate(zip(SLOTS,[.10,.57,1.02],colors)):
        angles=np.arange(count)*pi*(3-sqrt(5))+.12*j
        if j==1: radius=np.linspace(.43,.68,count)
        if j==2: radius=np.linspace(.77,1.14,count)
        xx,yy=radius*np.cos(angles),radius*np.sin(angles)
        zz=f(xx,yy)+.085
        a.scatter(xx,yy,zz,s=42 if j==0 else (23 if j==1 else 16),c=c,edgecolors=WHITE if j!=0 else PURPLE,lw=.45,depthshade=False)
    text(ax,211,75,f'{MU} functional slots',13.1,PURPLE,True)
    for j,(color,n,lab) in enumerate(zip(colors,SLOTS,['Ordinary matter','Torque','Vacuum'])):
        ax.scatter([32+128*j],[344],s=40,c=color,edgecolors=PURPLE if j==0 else WHITE,lw=.6)
        text(ax,42+128*j,344,f'{n} {lab}',9.6,INK,True,'left')
    text(ax,210,365,'Node positions do not imply spatial adjacency.',9.5,MUTED)
    line(ax,414,74,414,383)
    text(ax,429,85,'Component',10.1,MUTED,True,'left')
    text(ax,603,85,'Raw (%)',10.1,MUTED,True,'right')
    text(ax,699,85,'Projected (%)',10.1,MUTED,True,'right')
    for i,(name,raw,proj,c) in enumerate(zip(['Ordinary matter','Torque','Vacuum','Radiation'],RAW,PROJECTED,[GOLD,CYAN,PURPLE,RED])):
        yy=111+i*38
        line(ax,429,yy+19,699,yy+19,GRID,.65)
        ax.add_patch(Rectangle((429,yy-5),7,10,fc=c,ec='none'))
        text(ax,443,yy,name,9.8,INK,False,'left')
        text(ax,603,yy,f'{100*float(raw):.5f}',10.4,MUTED,False,'right')
        text(ax,699,yy,f'{100*float(proj):.5f}',10.5,INK,True,'right')
    text(ax,429,264,'Exact total',10.7,INK,True,'left')
    text(ax,603,264,'100.00000',10.4,INK,True,'right')
    text(ax,699,264,'100.00000',10.4,INK,True,'right')
    xx=429
    for q,c in zip(PROJECTED,[GOLD,CYAN,PURPLE,RED]):
        width=270*float(q)
        ax.add_patch(Rectangle((xx,282),width,16,fc=c,ec='none'))
        xx+=width
    text(ax,429,315,'Projected allocation',10.3,MUTED,False,'left')
    text(ax,429,339,r'Matter $\times\,17/18$ then $\times\,1.036$',10.7,INK,False,'left')
    text(ax,429,359,r'$\Omega_r=1/528$',11.5,RED,True,'left')
    text(ax,429,378,r'$\Omega_{\rm DE}=1-\Omega_{\rm OM}-\Omega_{\rm DM}-\Omega_r$',10.3,INK,False,'left')
    footer(ax,405,f'Functional partition: {SLOTS[0]} + {SLOTS[1]} + {SLOTS[2]} = {MU}  |  Radiation is a projected share, not another slot class.')
    return fig
BUILDERS=(figure_1,figure_2,figure_3,figure_4,figure_5)
def export_figures(root=None,preview=False):
    """Export 600-DPI PNG and hybrid PDF, with vector labels and diagrams."""
    verify()
    root=Path.cwd() if root is None else Path(root).expanduser()
    root.mkdir(parents=True,exist_ok=True)
    n=1
    while True:
        stem='TBP_Legacy_600dpi' if n==1 else f'TBP_Legacy_600dpi_{n}'
        folder,archive=root/stem,root/(stem+'.zip')
        if not folder.exists() and not archive.exists(): break
        n+=1
    folder.mkdir()
    with mpl.rc_context(STYLE):
        for i,(name,builder) in enumerate(zip(NAMES,BUILDERS),1):
            fig=builder()
            try:
                fig.savefig(folder/name,dpi=DPI,format='pdf',metadata={'Title':f'TBP | Figure {i}','Creator':'TBP_Legacy_Restored.py','CreationDate':None,'ModDate':None})
                fig.savefig(folder/Path(name).with_suffix('.png'),dpi=DPI,format='png')
                if preview: plt.show()
            finally: plt.close(fig)
    with ZipFile(archive,'x',compression=ZIP_DEFLATED) as out:
        for name in NAMES:
            for fn in [name,str(Path(name).with_suffix('.png'))]:
                out.write(folder/fn,arcname=fn)
    with ZipFile(archive) as check:
        if len(check.namelist())!=10 or check.testzip() is not None: raise RuntimeError('Invalid archive')
    print('PDF and PNG folder:',folder.resolve())
    print('ZIP file:',archive.resolve())
    return archive
if __name__=='__main__':
    if '--check' in sys.argv: verify()
    else: export_figures()
