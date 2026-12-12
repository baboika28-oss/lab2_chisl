import csv, json, math
from pathlib import Path
from dataclasses import asdict
from lab2 import *

ROOT=Path(__file__).parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
rows=[]; histories={}
def run(section,name,method,eps=None,budget=None,interval=(-2,2),A=1,B=0):
    f,fstar,mins=FUNCTIONS[name]; fun=f if section!='scale' else lambda x:A*f(x)+B
    fn=brent if method=='Брент' else METHODS[method]
    kw={'eps':eps}
    if budget is not None: kw['budget']=budget
    r=fn(fun,*interval,**kw)
    ex,ef=errors(r.x,f,fstar,mins) if r.x is not None else (None,None)
    key=f'{section}_{name}_{method}_{eps}_{budget}_{interval[0]}_{A}_{B}'
    histories[key]=asdict(r)
    row=dict(section=section,function=name,method=method,eps=eps,budget=budget,start=interval[0],A=A,B=B,nf=r.nf,L=r.b-r.a,a=r.a,b=r.b,x=r.x,fx=r.fx,Ex=ex,Ef=ef,shift_Ef=None if r.fx is None else r.fx-(A*fstar+B),iterations=r.iterations,reason=r.reason,planned=r.planned,key=key)
    rows.append(row)
    if budget is not None: assert r.nf<=budget
    if r.reason=='точность': assert r.b-r.a<=2*eps
    if section in ('accuracy','budget','special','brent') and r.x is not None:
        assert r.a<=mins[1]+1e-14 and r.b>=mins[0]-1e-14, row
    return row

for name in ['f1','f2','f3','f4','f5','f6']:
    for eps in [1e-2,1e-4,1e-6]:
        for method in METHODS: run('accuracy',name,method,eps)
for name in ['f0','edge']:
    for method in METHODS: run('special',name,method,1e-4)
for name in ['f3','f6']:
    for n in [10,20,40]:
        for method in METHODS: run('budget',name,method,budget=n)
for interval in [(-2,2),(.5,2)]:
    for method in METHODS: run('nonunimodal','g',method,1e-4,interval=interval)
for name in ['f3','f5']:
    for A in [1e-12,1,1e12]:
        for B in [0,1e16]: run('scale',name,'Золотое',1e-6,A=A,B=B)
for name in ['f3','f4','f5']:
    for eps in [1e-4,1e-6]:
        for method in ['Золотое','Брент']: run('brent',name,method,eps)
with (OUT/'results.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
with (OUT/'histories.json').open('w',encoding='utf-8') as f: json.dump(histories,f,ensure_ascii=False,separators=(',',':'))
print('Запусков:',len(rows))

# Проверка первого изменённого сравнения с повышенной точностью.
from decimal import Decimal, localcontext
changes=[]
for row in rows:
    if row['section']!='scale' or row['B']==0:
        continue
    power=2 if row['function']=='f3' else 4
    for i, z in enumerate(histories[row['key']]['history'],1):
        with localcontext() as ctx:
            ctx.prec=80
            c=(Decimal.from_float(z['c'])-Decimal('0.37'))**power
            d=(Decimal.from_float(z['d'])-Decimal('0.37'))**power
            A=Decimal(str(row['A'])); B=Decimal(str(row['B']))
            exact_c=A*c+B; exact_d=A*d+B
        if (z['fc']<=z['fd'])!=(exact_c<=exact_d):
            changes.append(dict(function=row['function'],A=row['A'],B=row['B'],step=i,c=z['c'],d=z['d'],float_fc=z['fc'],float_fd=z['fd'],decimal_fc=str(exact_c),decimal_fd=str(exact_d)))
            break
with (OUT/'rounding.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['function','A','B','step','c','d','float_fc','float_fd','decimal_fc','decimal_fd']);w.writeheader();w.writerows(changes)
