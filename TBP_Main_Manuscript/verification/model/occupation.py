"""Exact transfer to the final mode after a sudden, prescribed contact change.
Independent lattice calculation uses both strings, no analytic vacuum as input."""
from common import *
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
import math
def number(A,w,k,a,b,L,end):
    def fn(x):
        h=math.tanh(x*L);load=b*x*(h if end=='N' else 1/h)
        return (w*w-x*x)/(w*w+x*x)*k/((x*x+w*w)*(x*x+A+a*x+load)-k)
    return quad(fn,0,math.inf,epsabs=1e-13,epsrel=1e-13)[0]/(2*math.pi*w)
def lattice(w,ell,a,b,M,end):
    th=theta(1,end);dx=2*math.sin(th/(2*M))/w;length=M*dx
    no=M*2 # long finite Dirichlet control for the open path, independent step
    do=18/no
    count=M-int(end=='D')
    n=2+count+no-1
    m=np.array([1.,1.]+[b*dx]*count+[a*do]*(no-1))
    if end=='N':m[1+count]/=2
    K=np.zeros((n,n));K[:2,:2]=[[w*w,-ell],[-ell,6.]]
    for nodes,s,wall in [([1]+list(range(2,2+count)),b/dx,end),([1]+list(range(2+count,n)),a/do,'D')]:
        for i,j in zip(nodes,nodes[1:]):
            K[i,i]+=s;K[j,j]+=s;K[i,j]-=s;K[j,i]-=s
        if wall=='D':K[nodes[-1],nodes[-1]]+=s
    M0=m**.5;H=K/np.outer(M0,M0)
    lam,V=eigh(H)
    assert lam.min()>0
    om=lam**.5;occ=(om-w)**2/(4*w*om)
    Ny=V[0]**2@occ
    l1=math.sqrt(2*b*w*w/length)
    c2=2*b*math.sin(th/M)**2/(dx*dx*length)
    dark=np.zeros(n);dark[0]=1
    dark[2:2+count]=-l1*dx/(b*math.sin(th/M))*np.sin(th*np.arange(1,count+1)/M)
    dark*=M0;dark/=np.linalg.norm(dark)
    H[0,1]=H[1,0]=-l1
    assert np.linalg.norm(H@dark-w*w*dark)<1e-8
    exact=c2/(c2+l1**2)*(1-l1/ell)**2
    Nd=(V.T@dark)**2@occ
    assert abs(Nd/Ny-exact)<5e-10
    return Ny,Nd,exact
o=[];mesh=[]
for z in rows('quench'):
    end=z['end'];kap=float(z['kappa']);s=int(z['elastic'])
    A,B,k,m=params('C',s);w=float(B)**.5;ell=k**.5
    L=theta(int(z['n']),end)/w;a=b=float(rho)/(2*kap**.5)
    d=float(z['d']);c2=2*b*w*w/L;K=k*d*d
    ny=number(A,w,k,a,b,L,end)
    ratio=c2/(c2+K)*(1-d)**2
    e=m*w*ratio*ny
    assert 0<e<float(z['excess'])
    o.append({**{u:z[u] for u in ['elastic','kappa','end','n','contact']},'Ny':ny,'factor':ratio,'Nd':ny*ratio,'C_trapped':e,'excess_other':float(z['excess'])-e})
    if s==1 and kap==1 and z['n']=='1' and z['contact']=='equal':
        r=next(t for t in rows('capture') if t['kappa']=='1' and t['elastic']=='1' and t['end']==end and t['contact']=='equal')
        assert abs(float(r['H'])/B-ratio)<1e-12
        for m0 in (12,24,48,96,192):
            nyh,ndh,ex=lattice(w,ell,a,b,m0,end)
            mesh.append(dict(end=end,M=m0,Ny_mesh=nyh,Ny_ideal=ny,Nd_mesh=ndh,Nd_ideal=ny*ratio,
                       ratio_err=abs(ndh/nyh-ex),continuum_rel_err=abs(ndh/(ny*ratio)-1)))
        assert mesh[-1]['continuum_rel_err']<2e-4
dump('occupation',o);dump('covariance',mesh)
print('Quantum projection',len(o),max(i['ratio_err'] for i in mesh),mesh[-1]['continuum_rel_err'])
