"""Two-stage finite input. Check exact waves and fluxes, then evolve the retarded system."""
from common import *
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
def case(end,ef,kap,sg,kind,fraction=.5):
    _,be,k,_=params('C',ef);w=float(be)**.5
    L=theta(1,end)/w;P=2*L;T=3*P;eps=-1 if end=='D' else 1
    g=float(rho)/kap**.5;b=fraction*g;a=g-b
    c2=2*b*w*w/L;d={'equal':math.sqrt(c2/k),'half':.5,'fixed':1.}[kind]
    l0=k**.5;l1=l0*d;Z=c2/(c2+l1*l1);Y=Z*(1-d)
    s=1j*w*sg;h=2*math.pi/T
    def core(t,j):
        # t measured within stage j. Derivatives evaluated from Fourier series.
        y0,da,l=(0,1,l0) if j==0 else (1,Y-1,l1)
        time=t+j*T
        ph=np.exp(s*time)
        def p(r):
            if r==-1:return (t-4*np.sin(h*t)/(3*h)+np.sin(2*h*t)/(6*h))/T
            return ((1 if r==0 else 0)+(-4*(h**r)*np.cos(h*t+r*np.pi/2)+(2*h)**r*np.cos(2*h*t+r*np.pi/2))/3)/T
        v=da*p(0)
        Y0=y0+da*p(-1)-v/(2*s);Y1=v-da*p(1)/(2*s)+s*Y0
        B=[da*(2*s*p(m)-p(m+2)/(2*s))/l for m in range(3)]
        return ph*B[0],ph*(B[1]+s*B[0]),ph*(B[2]+2*s*B[1]+s*s*B[0]),ph*Y0,ph*Y1
    def analytic(points,idx):
        # idx counts periods, points are relative to their start
        parts=[core(points+(j%3)*P,j//3) for j in range(idx+1)]
        q,v,acc,y,z=parts[-1];l=l0 if idx<3 else l1
        fp=sum((-eps)**(idx-j)*r[1]for j,r in enumerate(parts))
        F=acc+6*q+a*v-l*y-b*(v-2*fp)
        return q,v,y,z,F
    def flux(N):
        X,W=leggauss(N);points=P*(1+X)/2
        budget=np.zeros(3);stability=1e6
        for j in range(6):
            q,v,y,z,F=analytic(points,j)
            ain=F/(2*np.sqrt(a));aout=np.sqrt(a)*v-ain
            budget+=np.array([W@(abs(ain)**2),W@(abs(aout)**2),W@np.imag(q.conj()*(F-a*v))])*P/2
            stability=min(stability,float(np.min(np.real(q.conj()*y))))
        return budget,stability
    (I,O,Q),st=flux(56);more=flux(86)[0]
    H=w*w*Y*Y/Z;E0=w*w
    assert st>-2e-11 and abs(I-more[0])/I<1e-12
    assert abs(I-O-H)/E0<2e-8 and abs(Q-sg*H/w)<3e-10
    x=np.linspace(0,L,117)
    # Build psi(x,2T) by direct forward and reflected waves. In the last period f=sum q.
    def last(u,i):
        return sum((-eps)**(5-j)*core(u+(j%3)*P,j//3)[i] for j in range(6))
    target=-l1*Y*np.exp(s*2*T)*np.sin(w*x)/(b*w)
    psi=last(P-x,0)+eps*last(x,0)
    pi=last(P-x,1)+eps*last(x,1)
    residual=max(np.max(abs(psi-target)),np.max(abs(pi-s*target)))
    assert residual<2e-10
    out=dict(end=end,elastic=ef,kappa=kap,sg=sg,contact=kind,fraction=fraction,d=d,w=w,P=P,
        A_final=Y,Z=Z,H=H,Hin=I,Hout=O,Q=Q,efficiency=H/I,field_error=residual,
        flux_error=abs(I-O-H)/E0,charge_error=abs(Q-sg*H/w),min_dot_sample=st)
    return out,(P,T,s,L,eps,a,b,l0,l1,analytic)
def forward(out,pars,tol):
    P,T,s,L,eps,a,b,l0,l1,analytic=pars
    prev=[];Z=np.zeros(4,complex);worst=0;gate=1;clock=0
    for j in range(8):
        l=l0 if j<3 else l1
        def rhs(t,state):
            q,v,y,z=state
            fp=v+sum((-eps)**(j-i)*solution(t)[1]for i,solution in enumerate(prev))
            F=analytic(t,j)[4] if j<6 else 0
            return [v,-6*q-(a-b)*v-2*b*fp+l*y+F,z,l*q+s*s*y]
        sol=solve_ivp(rhs,(0,P),Z,rtol=tol,atol=.03*tol,method='DOP853',dense_output=True)
        assert sol.success
        prev.append(sol.sol);Z=sol.y[:,-1]
        t=np.linspace(0,P,65);q,v,y,z=sol.sol(t)
        if j<6:ref=analytic(t,j)[:4]
        else:
            yr=out['A_final']*np.exp(s*(j*P+t));ref=[np.zeros_like(t)]*2+[yr,yr*s]
            clock=max(clock,float(np.max(abs(q))))
        worst=max(worst,float(np.max(abs(np.array([q,v,y,z])-np.array(ref)))))
        gate=min(gate,float(np.min((q.conj()*y).real)))
    assert worst<max(2e-8,tol*5e3)
    return dict(end=out['end'],sg=out['sg'],rtol=tol,err=worst,late_graph=clock,lower_dot=gate)
table=[];direct=[]
for end in 'DN':
 for ef in [0,1]:
  for kap in [1,.1]:
   for sg in [-1,1]:
    for kind in ['equal','half','fixed']:
        d,p=case(end,ef,kap,sg,kind);table.append(d)
        if kind=='equal' and ef and kap==1:
            for tol in (1e-8,1e-11):direct.append(forward(d,p,tol))
dump('capture',table);dump('delay_ivp',direct)
print('Pulses',len(table),max(r['field_error'] for r in table),max(r['flux_error']for r in table))
print('Delay',len(direct),max(r['err'] for r in direct if r['rtol']==1e-11))
