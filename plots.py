import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lab2 import FUNCTIONS
ROOT=Path(__file__).parent
OUT=ROOT/'results'; P=OUT/'plots'; P.mkdir(exist_ok=True)
df=pd.read_csv(OUT/'results.csv'); h=json.loads((OUT/'histories.json').read_text())
plt.rcParams.update({'font.size':10,'figure.dpi':160,'axes.grid':True,'grid.alpha':.25})
styles={'Сетка':('o','-'),'Дихотомия':('s','--'),'Золотое':('^','-.'),'Фибоначчи':('d',':')}
def save(name):
    plt.tight_layout(); plt.savefig(P/(name+'.png'),bbox_inches='tight'); plt.close()
for ratio in (False,True):
    plt.figure(figsize=(7,2.7))
    for m in ['Дихотомия','Золотое','Фибоначчи']:
        row=df[(df.section=='accuracy')&(df.function=='f3')&(df.method==m)&(df.eps==1e-6)].iloc[0]
        steps=h[row.key]['history']; L=np.array([4]+[z['nb']-z['na'] for z in steps]); marker,ls=styles[m]
        y=L[1:]/L[:-1] if ratio else L
        plt.plot(range(len(y)),y,marker=marker,ms=3,linestyle=ls,color='black',label=m)
    plt.xlabel('Итерация k'); plt.ylabel('rₖ' if ratio else 'Lₖ');
    if not ratio: plt.yscale('log')
    plt.legend(); save('ratio' if ratio else 'length')
plt.figure(figsize=(7,2.8))
for m,(marker,ls) in styles.items():
    q=df[(df.section=='accuracy')&(df.function=='f3')&(df.method==m)&df.x.notna()].sort_values('eps');plt.loglog(q.eps,q.nf,marker=marker,linestyle=ls,color='black',label=m)
plt.gca().invert_xaxis();plt.xlabel('Требуемая точность εₓ');plt.ylabel('Nf');plt.legend();save('accuracy')
for col, label in [('L','Итоговая длина L'),('Ex','Ошибка Eₓ'),('Ef','Ошибка Ef')]:
    plt.figure(figsize=(7,2.8))
    for m,(marker,ls) in styles.items():
        q=df[(df.section=='budget')&(df.function=='f3')&(df.method==m)].sort_values('nf');plt.semilogy(q.nf,q[col],marker=marker,linestyle=ls,color='black',label=m)
    plt.xlabel('Фактические затраты Nf');plt.ylabel(label);plt.legend();save('budget_'+col)
# Отдельные графики для двух интервалов.
for left in [-2,.5]:
    plt.figure(figsize=(7,2.5)); xs=np.linspace(left,2,500); g=FUNCTIONS['g'][0]
    plt.plot(xs,[g(x) for x in xs],color='black');plt.scatter([1.2],[0],marker='o',color='black',label='Глобальный минимум');
    if left==-2:plt.scatter([-.8],[.15],marker='x',color='black',label='Локальный минимум')
    plt.xlabel('x');plt.ylabel('g(x)');plt.legend();save('g_full' if left==-2 else 'g_short')
for left in [-2,.5]:
    plt.figure(figsize=(7,3.0))
    for m,(marker,ls) in styles.items():
        if m=='Сетка':continue
        row=df[(df.section=='nonunimodal')&(df.method==m)&(df.start==left)].iloc[0]; steps=h[row.key]['history']; a=[left]+[z['na'] for z in steps];b=[2]+[z['nb'] for z in steps]
        plt.plot(a,linestyle=ls,color='black',label=m+' (aₖ)');plt.plot(b,linestyle=ls,color='gray',label=m+' (bₖ)')
    plt.axhline(1.2,color='black',linewidth=.8,linestyle=(0,(1,1)),label='x* = 1.2');plt.xlabel('Итерация k');plt.ylabel('Границы интервала');plt.legend(ncol=2,fontsize=7);save('history_full' if left==-2 else 'history_short')
# При f6 нулевые ошибки отображаются на линейной шкале (без замены нуля).
plt.figure(figsize=(7,2.7))
for m,(marker,ls) in styles.items():
    q=df[(df.section=='budget')&(df.function=='f6')&(df.method==m)].sort_values('nf');plt.plot(q.nf,q.Ex,marker=marker,linestyle=ls,color='black',label=m)
plt.yscale('symlog',linthresh=1e-7);plt.xlabel('Nf');plt.ylabel('Eₓ для f6');plt.legend();save('budget_f6')
for col,label in [('L','Итоговая длина L для f6'),('Ef','Ошибка Ef для f6')]:
    plt.figure(figsize=(7,2.7))
    for m,(marker,ls) in styles.items():
        q=df[(df.section=='budget')&(df.function=='f6')&(df.method==m)].sort_values('nf');plt.plot(q.nf,q[col],marker=marker,linestyle=ls,color='black',label=m)
    plt.yscale('log' if col=='L' else 'symlog',**({} if col=='L' else {'linthresh':1e-14}));plt.xlabel('Nf');plt.ylabel(label);plt.legend();save('budget_f6_'+col)
