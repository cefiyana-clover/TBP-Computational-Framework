from pathlib import Path
import csv,io,json,math
from fractions import Fraction as F
from zipfile import ZipFile
from mpmath import mp
R=Path(__file__).resolve().parents[1];OUT=R/'results'
mp.dps=65
rho=F(36,19009)
def params(sector,s=1):
    nu,k,m=(6,12,6) if sector=='C' else (12,16,9)
    return nu,nu+s*rho*F(k,nu),k,m
def theta(n,end):return math.pi*(n-(.5 if end=='N' else 0))
def num(v):
    return mp.mpf(v.numerator)/v.denominator if isinstance(v,F) else mp.mpf(v)
def fmt(v,n=21):return mp.nstr(v,n)
def dump(key,data):
    with (OUT/(key+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def put(key,obj):(OUT/(key+'.json')).write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=str)+'\n',encoding='utf8')
def rows(k):return list(csv.DictReader(io.StringIO((OUT/(k+'.csv')).read_text(encoding='utf8'))))
def read(k):return json.loads((OUT/(k+'.json')).read_text(encoding='utf8'))
def parent(name):
    with ZipFile(R/'parent/TBP_Pemurnian_P4.zip')as z:
        return z.read('TBP_Pemurnian_P4/'+name)
def parent_rows(name):return list(csv.DictReader(io.StringIO(parent('results/'+name+'.csv').decode('utf8'))))
