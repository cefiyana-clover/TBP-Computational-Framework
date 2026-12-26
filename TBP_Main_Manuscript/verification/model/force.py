"""Separate the finite-length interaction from the contact subtraction.
This is a conditional wall-force diagnostic, not a law of motion of the boundary.
"""
from common import *
from scipy.integrate import quad
from scipy.optimize import brentq
from functools import lru_cache
from math import exp, log1p, pi, sqrt, tanh
def integ(f,lo=0,hi=math.inf):
    return quad(f,lo,hi,epsabs=1e-12,epsrel=2e-12,limit=250)[0]
@lru_cache(None)
def profile(s):
    return tuple((n,float(B),k,m)for n,B,k,m in [params(sec,s) for sec in 'CN'])+((6,6.,0,4),(12,12.,0,16))
def force(s,a,b,d,L,end,which='force',cut=4):
    r=1 if end=='N' else -1
    def f(t):
        x=t/(2*L)
        y=0.
        for n,B,k,m in profile(s)[:cut]:
            M=x*x+n+a*x-k*d*d/(x*x+B)
            R=(b*x-M)/(b*x+M)
            z=r*R*exp(-t)
            y+=m*(log1p(-z)if which=='energy' else t*z/(1-z))
        return y
    z=integ(f,0,45)
    return z/(4*pi*L) if which=='energy' else -z/(4*pi*L*L)
def vac(s,a,b,d,L,end):
    def f(x):
        load=b*x*(tanh(x*L) if end=='N' else 1/tanh(x*L))
        return sum(m*log1p(-k*d*d/((n+x*x+a*x+load)*(x*x+B))) for n,B,k,m in profile(s)[:2])/(2*pi)
    return integ(f)
def quench(s,a,b,d,L,end):
    def f(x):
        load=b*x*(tanh(x*L) if end=='N' else 1/tanh(x*L))
        return sum(m*k*(1-d)/((n+x*x+a*x+load)*(x*x+B)-k) for n,B,k,m in profile(s)[:2])/pi
    return integ(f)
balance=[];cost=[];checks=[]
for s in (0,1):
 w=sqrt(params('C',s)[1])
 for kap in [1,.1]:
  for frac in (.25,.5,.75):
    g=float(rho)/sqrt(kap);b=g*frac;a=g-b
    for end in 'DN':
     for j in (1,2,3):
        L=theta(j,end)/w;c2=2*b*w*w/L
        def balance_at(d,cut=4):
            return force(s,a,b,d,L,end,cut=cut)*L/w+12*d*d/(12*d*d+c2)
        F0=balance_at(0.);F1=balance_at(1.)
        if end=='D':
            assert -35/(24*j)<=F0<=-35/(24*j)*(1-b/(2*L))
            assert (F1<0)==(j==1)
        else:assert min(F0,F1)>0
        def solve(cut):
            if balance_at(0.,cut)*balance_at(1.,cut)>0:return ''
            d=brentq(balance_at,0.,1.,args=(cut,),xtol=1e-15)
            assert abs(balance_at(d,cut))<2e-12
            return d
        dstar=solve(4);partial=solve(2)
        balance.append(dict(elastic=s,kappa=kap,frac=frac,end=end,n=j,L=L,F0=F0,F1=F1,
              d_star=dstar,U_star=12*dstar*dstar/(c2+12*dstar*dstar) if dstar else '',d_15_control=partial))
        if frac!=.5:continue
        d=math.sqrt(c2/12)
        fd=force(s,a,b,d,L,end);f0=force(s,a,b,0,L,end)
        hh=L*1e-4
        deriv=lambda f:(f(L-2*hh)-8*f(L-hh)+8*f(L+hh)-f(L+2*hh))/(12*hh)
        er=abs(fd+deriv(lambda u:force(s,a,b,d,u,end,'energy')))
        er2=abs(fd-f0+deriv(lambda u:vac(s,a,b,d,u,end)-vac(s,a,b,0,u,end)))
        assert er<2e-9 and er2<3e-10
        checks.append(dict(elastic=s,kappa=kap,end=end,n=j,force=fd,force_zero=f0,diff=fd-f0,
                       derivative_err=er,contact_subtraction_err=er2))
        for key,d1 in [('equal',d),('half',.5),('off',0.)]:
            Ui=vac(s,a,b,1.,L,end);Uf=vac(s,a,b,d1,L,end)
            W=quench(s,a,b,d1,L,end);X=W+Ui-Uf
            assert Ui<Uf+1e-14 and W>0 and X>0
            cost.append(dict(elastic=s,kappa=kap,end=end,n=j,contact=key,d=d1,Uin=Ui,Uout=Uf,work=W,excess=X))
dump('balance',balance);dump('force_checks',checks);dump('quench',cost)
print('Wall and vacuum',len(balance),len(checks),len(cost),max(i['derivative_err']for i in checks),max(i['contact_subtraction_err']for i in checks))
