"""Lossy endpoint and higher-order stability checks, independent of the comparison module."""
from common import *
loss=[];limits=[]
for sec in 'CN':
    A,B,k,m=params(sec);B=num(B);w=mp.sqrt(B)
    for end in 'DN':
        th=mp.pi/(2 if end=='N' else 1)
        L=th/w;a=b=num(rho)/2
        c2=2*b*B/L
        for label,K in [('full',k),('equal',c2)]:
            U=K/(K+c2);Z=1-U
            for eta in map(num,['.001','1e-6','1e-9','1e-12']):
                def eq(x):
                    # Direct feedback with a nonideal endpoint. Same root without using cotangent.
                    e=mp.exp(2j*(x*L-th)-2*eta)
                    return ((A-x*x-1j*a*x)*(B-x*x)-K)*(1-e)-1j*b*x*(B-x*x)*(1+e)
                z=mp.findroot(eq,w*(1-1j*U*eta/th),solver='newton',tol=mp.mpf('1e-54'))
                val=-mp.im(z)/w
                assert val>0 and abs(eq(z))<mp.mpf('1e-45')
                loss.append(dict(sector=sec,end=end,contact=label,eta=fmt(eta),loss=fmt(val),limit=fmt(U*eta/th),
                                ratio=fmt(val*th/(U*eta)),residual=fmt(abs(eq(z)),8)))
            assert abs(val*th/(U*eta)-1)<mp.mpf('1e-9')
    for m0 in map(num,['1e-4','1','1e4']):
        w0=w*m0
        limits.append(dict(sector=sec,multiplier=fmt(m0),freq=fmt(w0),echo_D=fmt(2*mp.pi/w0),
            echo_product=fmt(2*mp.pi/w0*w0),gate_over_gap_P3=fmt(num(F(1936,9))*100000*mp.sqrt(6)/(mp.e*num(F(1936,9))*w))))
dump('mirror_loss',loss);dump('dilation',limits)
print('Nonideal endpoint',len(loss),'dilation',len(limits))
