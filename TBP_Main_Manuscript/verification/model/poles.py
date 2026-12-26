"""Outgoing pole on the retarded sheet. Continuum test, degeneracy and spatial mismatch."""
from common import *
def solve(sec,end,contact,typ,u,ef=1):
    A,B,k,_=params(sec,ef);B=num(B);w=mp.sqrt(B)
    th=mp.pi/(2 if end=='N' else 1)
    L=th/w;a=b=num(rho)/2
    c2=2*b*B/L;K=c2 if contact=='equal' else num(k)
    total=c2+K;Z=c2/total;U=K/total
    delay=4*a*B/total;gam=delay*w*U*Z/2
    if typ=='length':
        length=L*(1+u);r=0;ps=0
        track=-U*u;att=gam*u*u
    else:
        length=L
        # v_y^2=1, v_s^2=v_q^2=1/2 or the equal-speed control; u is k/w
        ps=B*u**2*(mp.mpf('.5') if typ=='speed' else 1)
        r=B*u**2-ps
        track=(ps+Z*r)/(2*B);att=gam*(r/(2*B))**2
    def det(x):
        arg=x*length-th
        return ((A-x*x-mp.j*a*x)*(B+r-x*x)-K)*mp.sin(arg)+b*x*(B+r-x*x)*mp.cos(arg)
    guess=w*(1+track)-ps/(2*w)
    root=mp.findroot(det,guess,df=lambda x:mp.diff(det,x),solver='newton',tol=mp.mpf('1e-53'))
    assert abs(det(root))<mp.mpf('1e-47')
    z=mp.sqrt(root**2+ps);sh=mp.re(z)/w-1;loss=-mp.im(z)/w
    if typ=='same':
        assert abs(z*z-B-ps)<mp.mpf('1e-48')
        loss=mp.mpf(0)
    else:assert loss>0
    q=loss/att if att else mp.mpf(0)
    return dict(sector=sec,end=end,contact=contact,kind=typ,change=fmt(u),shift=fmt(sh),linear=fmt(track),loss=fmt(loss),
        leading_loss=fmt(att),width_ratio=fmt(q) if att else '',shift_ratio=fmt(sh/track),residual=fmt(abs(det(root)),8))
rr=[];tests=[]
for sec in 'CN':
 for end in 'DN':
  for contact in ('full','equal'):
    for kind,us in [('length',['-.001','.001','-.00001','.00001','-1e-8','1e-8','-1e-11','1e-11']),
                    ('speed',['.01','.001','.0001','.00001']),('same',['.1','.01'])]:
        arr=[solve(sec,end,contact,kind,num(u))for u in us]
        rr.extend(arr)
        if kind!='same':
            assert abs(float(arr[-1]['shift_ratio'])-1)<1e-6
            assert abs(float(arr[-1]['width_ratio'])-1)<1e-6
    # Extract charge weight and measured delay directly off the real axis.
    A,B,k,_=params(sec);B=num(B);w=mp.sqrt(B);th=mp.pi/(2 if end=='N' else 1)
    L=th/w;a=b=num(rho)/2
    c2=2*b*B/L;K=c2 if contact=='equal' else num(k)
    def D0(z):return A-z*z+b*z*mp.cot(z*L-th)
    def S(z):
        d=D0(z)-K/(B-z*z)
        return -(d+mp.j*a*z)/(d-mp.j*a*z)
    inc=mp.mpf('1e-22')
    z=w+mp.j*inc;G=1/(B-z*z-K/(D0(z)-mp.j*a*z))
    em=abs((B-z*z)*G-c2/(c2+K))
    dtau=abs(((S(w+inc)-S(w-inc))/(-2j*inc))/(4*a*B/(K+c2))-1)
    un=max(abs(abs(S(w*r))-1) for r in map(num,['.93','1.01','1.41']))
    assert max(em,dtau)<mp.mpf('1e-16') and un<mp.mpf('1e-58')
    tests.append(dict(sector=sec,end=end,contact=contact,atom_error=fmt(em),delay_rel_error=fmt(dtau),unitarity_error=fmt(un)))
dump('poles',rr);dump('residue',tests)
# Gaussian spatial wave packet. 3D exact KG evolution checked via spectral quadrature.
import numpy as np
from scipy.integrate import quad
sp=[]
for sec in 'CN':
 w=math.sqrt(params(sec)[1])
 for u in [.5,1,2,4,8,16]:
    R0=u/w;sigma=math.sqrt(1.5)/R0;W=math.sqrt(w*w+1.5*sigma*sigma)
    for t in [0,1/w,4/w,16/w]:
        def f(z,j):
            k=z*sigma;om=math.sqrt(w*w+k*k)
            a=np.exp(-z*z/2)
            y=a*(math.cos(om*t)+1j*W/om*math.sin(om*t))
            p=a*(-om*math.sin(om*t)+1j*W*math.cos(om*t))
            dy=-k/(sigma*sigma)*y+a*k/om*(-t*math.sin(om*t)+1j*W/om*(t*math.cos(om*t)-math.sin(om*t)/om))
            return 4*z*z/math.sqrt(math.pi)*[abs(y)**2,abs(dy)**2,(abs(p)**2+om**2*abs(y)**2)/2,(np.conj(y)*p).imag][j]
        n,r2,e,q=[quad(lambda z:f(z,j),0,12,epsabs=1e-11,epsrel=1e-11,limit=500)[0]for j in range(4)]
        assert abs(e/q/W-1)<5e-11 and abs(q/W-1)<5e-11
        if not t:assert abs(math.sqrt(r2/n)/R0-1)<2e-12
        sp.append(dict(sector=sec,wR=u,wt=round(t*w,7),min_over_gap=W/w,width_ratio=math.sqrt(r2/n)/R0,
                     energy_error=abs(e/W**2-1),charge_error=abs(q/W-1)))
dump('space',sp)
print('Roots, residues, spatial evolution',len(rr),len(tests),len(sp))
