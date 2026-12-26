"""Exact projection, contact costs, resonant phase, comparative spatial scale."""
from common import *
import sympy as s
import numpy as np
from scipy.linalg import eigh
l,c,d,w,L,a,b,x,t,A,B=s.symbols('l c d w L a b x t A B',positive=True)
h=l*l+c*c
V=s.Matrix([[c,-l],[l,c]])
assert V*V.T==h*s.eye(2) and V*s.Matrix([l,c])==s.Matrix([0,h])
assert s.simplify(w**2*L*b*(l/(b*w))**2/2-l**2*L/(2*b))==0
# Pole coefficient at z=w and L=L* (cosine divided out).
H=l*l+2*b*w*w/L
Z=2*b*w*w/(L*H);U=l*l/H
u=-w*U
X=s.symbols('X',real=True)
v=s.symbols('v',real=True)
delta=L*(w+u)
lin=-l*l*delta-2*b*w*w*u
quad=-l*l*L*(u+v)-2*w*u*delta*(A-w*w-s.I*a*w)-b*w*(3*u*u+2*w*v)
assert s.cancel(lin)==0 and s.cancel(quad.diff(v)+L*H)==0
d2=quad.subs(v,0)/(L*H)
assert s.cancel(s.im(quad)/(L*H)+2*a*w**4*Z*U/H)==0
# Retarded local spectral atom from exact ratio, q and y Green.
assert s.cancel(b*w/(l*l*L+2*b*w*w)*2*w-Z)==0
# Independent irreducibility over the rationals, two storage hypotheses
ratios={}
for ef in (0,1):
    r=params('N',ef)[1]/params('C',ef)[1]
    assert math.isqrt(r.numerator)**2!=r.numerator or math.isqrt(r.denominator)**2!=r.denominator
    ratios[ef]=str(r)
# Two-pulse exact algebra: the resonant drive integral and positive constraint.
p=s.Function('p')(t);Y=s.Function('Y')(t)
f=Y+s.I*Y.diff(t)/(2*w)
q=s.expand(f.diff(t,2)+2*s.I*w*f.diff(t)).subs(Y.diff(t,3),p.diff(t,2)).subs(Y.diff(t),p)
assert s.simplify(q-s.I*(2*w*p+p.diff(t,2)/(2*w)))==0
ang=s.symbols('ang',real=True);r=s.sin(ang)**4
assert s.trigsimp(s.diff(r,ang,2)+4*r-12*s.sin(ang)**2*s.cos(ang)**2)==0
assert s.expand(s.expand_trig(sum(r.subs(ang,ang+j*s.pi/3)for j in range(3))-s.Rational(9,8))).subs(s.cos(ang)**4,(1-s.sin(ang)**2)**2).subs(s.cos(ang)**2,1-s.sin(ang)**2).expand()==0
Yf=c*c*(1-d)/(d*d*l*l+c*c)
assert s.cancel(d*l*Yf+c*c*(1/l+(Yf-1)/(d*l)))==0
# SI dimensions [mass,length,time] and dilation of the echo invariant.
hb=s.Matrix([1,2,-1]);E=s.Matrix([1,2,-2]);time=s.Matrix([0,0,1])
assert E+time==hb
# log variables Omega, omega, gap, echo time, R and E, constraints fixed incl P3 bridge
mat=s.Matrix([[-1,1,0,0,0,0],[0,-1,1,0,0,0],[0,1,0,1,0,0],[0,0,0,0,1,-1],[-1,0,0,0,0,1]])
assert mat.rank()==5 and mat*s.Matrix([1,1,1,-1,1,1])==s.zeros(5,1)
assert mat[:4,:].rank()==4
put('exact',dict(N2_over_C2=ratios,rank_without_bridge=4,rank_with_bridge=5,
    dilation=[1,1,1,-1,1,1],dark_projection=True,quadratic_decay=True,folding=True,SI=True))
res=[];disc=[]
for sec in ('C','N'):
 for ef in (0,1):
    nu,be,k,m=params(sec,ef);w0=math.sqrt(be)
    for end in ['D','N']:
     for n in (1,2,3):
      th=theta(n,end);Len=th/w0
      for kap in (1,.1):
       g=float(rho)/math.sqrt(kap)
       for f in (.25,.5,.75):
        bb=g*f;aa=g-bb;c2=2*bb*be/Len
        for name,d0 in [('full',1.),('equal',math.sqrt(c2/k))]:
            l2=k*d0*d0;H=l2+c2;z=c2/H;u=l2/H
            delay=4*aa*be/H;loss=delay*w0*z*u/2
            assert 0<d0<=1 and abs(z+u-1)<2e-15
            res.append(dict(sector=sec,elastic=ef,end=end,n=n,kappa=kap,frac=f,contact=name,d=d0,
                w=w0,L=Len,g_open=aa,g_return=bb,Z=z,U=u,delay=delay,loss_coeff=loss,echo_gap=2*th))
      if n==1 and ef==1:
       # Lumped string and graph, independent generalised symmetric eigenproblem.
       # A dashpot on q annihilates this eigenvector exactly.
       b0=float(rho)/2
       for name,d0 in [('full',1.),('equal',math.sqrt(2*b0*be/(Len*k)))]:
        ell=math.sqrt(k)*d0;z0=1/(1+ell**2*Len/(2*b0*be))
        errors=[]
        for M in (12,24,48,96,192):
            dx=2*math.sin(th/(2*M))/w0;length=M*dx
            nodes=M-int(end=='D')
            masses=np.array([1.,1.]+[b0*dx]*nodes)
            if end=='N':masses[-1]*=.5
            K=np.zeros((nodes+2,nodes+2))
            K[:2,:2]=[[float(be),-ell],[-ell,nu]]
            for j in range(M):
                col=np.zeros(nodes+2);col[1+j]=1
                if j+2<len(col):col[2+j]=-1
                K+=b0/dx*np.outer(col,col)
            lam,V=eigh(K,np.diag(masses))
            idx=np.argmin(abs(lam-float(be)));mode=V[:,idx]
            part=mode[0]**2;err=abs(part/z0-1)
            z_exact=1/(1+ell**2*length*dx**2/(2*b0*math.sin(th/M)**2))
            assert min(lam)>0 and abs(lam[idx]-float(be))<1e-8 and abs(mode[1])<2e-9
            assert abs(part/z_exact-1)<2e-8
            errors.append(err)
            disc.append(dict(sector=sec,end=end,contact=name,M=M,Lh=length,eig_error=abs(lam[idx]-float(be)),
                   graph_leak=abs(mode[1]),Zmesh=part,Zcontinuum=z0,relative=err))
        assert min(x/y for x,y in zip(errors,errors[1:]))>3.8
dump('resonances',res);dump('mesh',disc)
print('Projection, phase and lattice OK',len(res),len(disc),ratios)
