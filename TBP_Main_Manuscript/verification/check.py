"""Offline checks of the distributed edition, using only the Python standard library."""
from pathlib import Path
import math, csv, json, hashlib
from fractions import Fraction as Q
from decimal import Decimal, getcontext
if not __debug__:
    raise SystemExit("Run without -O")
getcontext().prec = 65
root = Path(__file__).resolve().parents[1]
def table(path):
    with (root/path).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
def sha(path):
    return hashlib.sha256((root/path).read_bytes()).hexdigest()
def check_files():
    manifest = (root/'SHA256SUMS.txt').read_text('utf8').splitlines()
    paths = set()
    for line in manifest:
        expected, path = line.split('  ',1)
        assert path not in paths, f"Duplicate manifest entry: {path}"
        paths.add(path)
        assert sha(path) == expected, path
    for row in table('notes/source_map.csv'):
        assert sha(row['path']) == row['sha256'], row['path']
    print('File hashes and source-map provenance OK:',len(manifest),'files.')
def check_reference_index():
    index = table('notes/labels.csv')
    labels = [r['label'] for r in index]
    assert len(labels) == len(set(labels))
    assert len([r for r in index if r['old'] and r['label'].startswith('eq:')]) == 94
    assert all(r['old']==r['number'] for r in index if r['old'])
    assert {r['number'] for r in index if r['label'].startswith('spec:')}=={'S'+str(i) for i in range(1,18)}
    pdfs = {p.stem for p in (root/'figures').glob('*.pdf')}
    pngs = {p.stem for p in (root/'figures').glob('*.png')}
    assert pdfs == pngs and len(pdfs) == 6
    stats = json.loads((root/'notes/typesetting.json').read_text('utf8'))
    assert stats['numbered_sections']==10 and stats['figures']==6
    assert stats['original_numbered_equations_retained']==94 and stats['new_numbered_equations']==17
    assert stats['overfull']==stats['undefined_references']==0
    print('Historical reference index OK: 94 retained and 17 additional numbered equations, 6 figure pairs.')
    print('The external SSRN manuscript is not part of this computational package and is not checked.')
def check_values():
    d, b = math.comb(4,2), 4
    n, mu = d*d, 2*d*d+b*b
    lam, h=Q(mu**2,d**2),Q(1,d*mu)
    rho=h/(1+h/n)
    assert (mu,lam,h,rho)==(88,Q(1936,9),Q(1,528),Q(36,19009))
    assert lam*h*h==Q(1,d**4)
    # The backward bound on matter/radiation equality is conditional on the assumed transfer law.
    matter=Q(119,396)*Q(1036,1000)
    vacuum=1-matter-h
    assert abs(float(matter/(h-h*vacuum/(4-h))-1)-197.4715165)<1e-6
    for row in table('data/P3/results/feedback_orders.csv'):
        u={'vacuum':h,'W':Q(1,24),'pro':Q(25,132),'e_pre':h/Q('137.036')}[row['port']]
        k=int(row['n'])
        assert Q(row['term_fraction'])==u*(-u/n)**(k-1)
        assert Q(row['tail_fraction'])==u/(1+u/n)*(-u/n)**k
    history=table('data/P5/results/comparison111.csv')
    assert len(history)==len({r['id'] for r in history})==111
    assert sum(bool(r['reference']) for r in history)==39
    assert all(not r['P5_new_particle'] and not Decimal(r['history_change'] or 0) for r in history)
    gaps=table('data/P5/results/gap_history.csv')
    assert len(gaps)==4
    for row in gaps:
        freq_sq, a=(6,Q(1,3)) if row['sector']=='C' else (12,Q(1,9))
        expected=math.sqrt(freq_sq*(1+int(row['elastic'])*rho*a))
        assert abs(expected-float(row['P5_at_resonance']))<1e-14 and not row['particle']
    pairs=[r for r in table('data/P5/results/pairwise.csv') if r['multiple']=='5']
    assert len(pairs)==21
    outside={r['numerator']+'/'+r['denominator'] for r in pairs
             if not Decimal(r['low'])<=Decimal(r['pred'])<=Decimal(r['high'])}
    assert outside=={'l1/l2','l1/pro','l2/pro'}
    print('Geometry, return coefficients, gaps, history and 21 ratio tests OK.')
def check_transfer():
    data=table('data/P5/results/link.csv')
    assert len(data)==8
    for row in data:
        mi,mf=Decimal(row['mu_i']),Decimal(row['mu_f'])
        assert 0<mf<mi<1
        direct=((1-mf).sqrt()-(mf*(1-mi)/mi).sqrt())**2
        assert abs(direct-Decimal(row['pred_T']))<Decimal('2e-18')
        if Decimal(row['step'])==Decimal('1e-11'):
            assert abs(direct-Decimal(row['flux_ratio']))<Decimal('3.23e-11')
            assert abs(direct-Decimal(row['mesh_ratio_192']))<Decimal('1.60e-5')
            print('S16',row['end'],format(direct,'.10f'))
    print('All eight slope predictions OK.')
if __name__=='__main__':
    check_files()
    check_reference_index()
    check_values()
    check_transfer()

