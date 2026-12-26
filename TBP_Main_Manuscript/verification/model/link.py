"""Parameter elimination test. Use real shifts only to predict transfer.
The source cost, covariance and imaginary shifts enter only after prediction."""
from common import *
cases=rows('poles')
out=[]
for end in 'DN':
    def slopes(h,contact):
        r=[t for t in cases if t['sector']=='C' and t['end']==end and t['kind']=='length' and t['contact']==contact]
        def find(x):return next(t for t in r if num(t['change'])==x)
        return (num(find(-h)['shift'])-num(find(h)['shift']))/(2*h)
    forecast=[]
    for h in map(num,('1e-3','1e-5','1e-8','1e-11')):
        ui=slopes(h,'full');uf=slopes(h,'equal')
        assert 0<uf<ui<1
        tr=(mp.sqrt(1-uf)-mp.sqrt(uf*(1-ui)/ui))**2
        forecast.append((h,ui,uf,tr))
    # Only now read observables to be compared.
    p=[t for t in rows('capture') if t['end']==end and t['elastic']==t['kappa']=='1' and t['contact']=='equal']
    assert len(p)==2
    flux=[(num(t['Hin'])-num(t['Hout']))/num(t['w'])**2 for t in p]
    mesh=[t for t in rows('covariance') if t['end']==end]
    occ=[num(t['Nd_mesh'])/num(t['Ny_mesh']) for t in mesh]
    assert [int(t['M'])for t in mesh]==[12,24,48,96,192]
    exact=next(num(t['factor'])for t in rows('occupation')if t['end']==end and t['kappa']==t['elastic']==t['n']=='1' and t['contact']=='equal')
    for h,ui,uf,tr in forecast:
        fluxerr=max(abs(u-tr)for u in flux)
        mesherr=abs(occ[-1]-tr)
        out.append(dict(end=end,step=fmt(h),mu_i=fmt(ui),mu_f=fmt(uf),pred_T=fmt(tr),
           flux_ratio=fmt(flux[0]),flux_abs_err=fmt(fluxerr),mesh_ratio_192=fmt(occ[-1]),
           mesh_abs_err=fmt(mesherr),continuum_T=fmt(exact),continuum_abs_err=fmt(abs(tr-exact)),
           delay_final_over_initial=fmt((1-uf)/(1-ui)),normalized_loss_final=fmt(uf*(1-uf))))
    assert abs(tr-exact)<mp.mpf('1e-13') and fluxerr<mp.mpf('1e-8') and mesherr<mp.mpf('5e-5')
    assert all(abs(v-tr)>abs(u-tr)for v,u in zip(occ,occ[1:]))
dump('link',out)
print('Real shifts versus pulsed energy and lattice covariance',len(out))
