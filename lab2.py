"""Поиск минимума без производных. Алгоритмы реализованы без scipy.optimize."""
from dataclasses import dataclass, field, asdict
import math

TAU = (math.sqrt(5)-1)/2

@dataclass
class Result:
    x: float | None
    fx: float | None
    a: float
    b: float
    iterations: int
    nf: int
    reason: str
    history: list = field(default_factory=list)
    planned: int | None = None

class Counter:
    def __init__(self, f):
        self.f, self.cache = f, {}
    def __call__(self, x):
        if x not in self.cache:
            self.cache[x] = self.f(x)
        return self.cache[x]
    def __len__(self):
        return len(self.cache)
    def new(self, *xs):
        return len(set(xs) - self.cache.keys())

def finish(f, a, b, history, reason, eps, planned=None):
    x = (a+b)/2
    if eps is not None and b-a <= 2*eps:
        reason = 'точность'
    fx = f(x)
    return Result(x, fx, a, b, len(history), len(f), reason, history, planned)

def grid(fun, a, b, eps=None, budget=None, limit=100000):
    minimum = math.ceil((b-a)/eps)+1 if budget is None else None
    # Один дополнительный узел защищает условие L <= 2 eps от округления шага.
    n = budget-1 if budget is not None else minimum+1
    if n+1 > limit and budget is None:
        return Result(None,None,a,b,0,0,'превышен лимит',[],minimum)
    f = Counter(fun); f(a); f(b)
    xs = [a+(b-a)*i/(n-1) for i in range(n)]
    xs[0], xs[-1] = a,b
    ys = [f(x) for x in xs]
    j = min(range(n), key=ys.__getitem__)
    left, right = xs[max(0,j-1)], xs[min(n-1,j+1)]
    hist = [dict(a=a,b=b,probes=xs,values=ys,na=left,nb=right,kind='сетка')]
    return finish(f,left,right,hist,'бюджет' if budget is not None else 'сетка',eps,n)

def compare_step(f,a,b,c,d,history,kind):
    fc,fd=f(c),f(d)
    na,nb=(a,d) if fc<=fd else (c,b)
    history.append(dict(a=a,b=b,c=c,d=d,fc=fc,fd=fd,na=na,nb=nb,kind=kind))
    return na,nb,fc<=fd

def dichotomy(fun,a,b,eps=None,budget=None,delta=None):
    f=Counter(fun); f(a); f(b); hist=[]
    delta = delta if delta is not None else (eps/10 if eps is not None else 1e-8)
    while eps is None or b-a>2*eps:
        mid=(a+b)/2; c,d=mid-delta,mid+delta
        if not a<c<d<b:
            return finish(f,a,b,hist,'округление / предел δ',eps)
        if budget is not None and len(f)+f.new(c,d)>budget-1:
            return finish(f,a,b,hist,'бюджет',eps)
        a,b,_=compare_step(f,a,b,c,d,hist,'дихотомия')
    return finish(f,a,b,hist,'точность',eps)

def golden(fun,a,b,eps=None,budget=None):
    f=Counter(fun); f(a); f(b); hist=[]
    c=b-TAU*(b-a); d=a+TAU*(b-a)
    while eps is None or b-a>2*eps:
        if not a<c<d<b:
            return finish(f,a,b,hist,'округление',eps)
        if budget is not None and len(f)+f.new(c,d)>budget-1:
            return finish(f,a,b,hist,'бюджет',eps)
        a,b,left=compare_step(f,a,b,c,d,hist,'золотое сечение')
        if left:
            d=c; c=b-TAU*(b-a)
        else:
            c=d; d=a+TAU*(b-a)
    return finish(f,a,b,hist,'точность',eps)

def fibonacci(fun,a,b,eps=None,budget=None):
    f=Counter(fun); f(a); f(b); hist=[]
    F=[0,1]
    if budget is not None:
        m=budget-2 # m-1 внутренних вычислений, плюс 2 конца и финал
        while len(F)<=m: F.append(F[-1]+F[-2])
    else:
        while len(F)<5 or F[-1]<(b-a)/(1.98*eps): F.append(F[-1]+F[-2])
        m=len(F)-1
    if m<4: return finish(f,a,b,hist,'бюджет',eps)
    planned=m
    c=a+(b-a)*F[m-2]/F[m]; d=a+(b-a)*F[m-1]/F[m]
    while m>=3 and (eps is None or b-a>2*eps):
        if m==3:
            # Из двух совпадающих теоретических точек сохраняем уже вычисленную.
            # Вторую смещаем на 1% половины длины вправо или влево.
            mid=c if c in f.cache else d
            eta=(b-a)*0.005
            if mid+eta<b: c,d=mid,mid+eta
            else: c,d=mid-eta,mid
        if not a<c<d<b:
            return finish(f,a,b,hist,'округление',eps,planned)
        if budget is not None and len(f)+f.new(c,d)>budget-1:
            return finish(f,a,b,hist,'бюджет',eps,planned)
        a,b,left=compare_step(f,a,b,c,d,hist,'последний шаг' if m==3 else 'Фибоначчи')
        hist[-1]['m']=m
        m-=1
        if m>=3:
            if left: d=c; c=a+(b-a)*F[m-2]/F[m]
            else: c=d; d=a+(b-a)*F[m-1]/F[m]
    return finish(f,a,b,hist,'бюджет' if budget is not None else 'план исчерпан',eps,planned)

def brent(fun,a,b,eps):
    f=Counter(fun); f(a); f(b); hist=[]
    x=w=v=a+(1-TAU)*(b-a); fx=fw=fv=f(x)
    previous=b-a
    while b-a>2*eps:
        mid=(a+b)/2; tol=eps*0.05
        u=None; kind='золотой шаг'
        if len({x,w,v})==3:
            # Разделенные разности по трем точкам: P(t)=fx+s(t-x)+q(t-x)(t-w).
            s=(fw-fx)/(w-x); q=((fv-fw)/(v-w)-s)/(v-x)
            if q>0 and math.isfinite(q):
                candidate=(x+w)/2-s/(2*q)
                if a+tol<candidate<b-tol and tol<=abs(candidate-x)<previous/2:
                    u=candidate; kind='парабола'
        if u is None:
            u=x+(1-TAU)*((b-x) if x<mid else (a-x))
        if abs(u-x)<tol:
            u=x+math.copysign(tol,u-x if u!=x else mid-x)
            kind='золотой шаг с минимальным смещением'
        if not a<u<b or u==x:
            return finish(f,a,b,hist,'округление',eps)
        fu=f(u); olda,oldb=a,b; oldx,oldfx=x,fx
        previous=abs(u-x)
        if fu<=fx:
            if u<x: b=x
            else: a=x
            v,fv=w,fw; w,fw=x,fx; x,fx=u,fu
        else:
            if u<x: a=u
            else: b=u
            if fu<=fw or w==x: v,fv=w,fw; w,fw=u,fu
            elif fu<=fv or v==x or v==w: v,fv=u,fu
        hist.append(dict(a=olda,b=oldb,c=oldx,d=u,fc=oldfx,fd=fu,na=a,nb=b,kind=kind))
        if a==olda and b==oldb:
            return finish(f,a,b,hist,'округление',eps)
    return finish(f,a,b,hist,'точность',eps)

METHODS={'Сетка':grid,'Дихотомия':dichotomy,'Золотое':golden,'Фибоначчи':fibonacci}
FUNCTIONS={
 'f1':(lambda x:x,-2,(-2,-2)), 'f2':(lambda x:-x,-2,(2,2)),
 'f3':(lambda x:(x-.37)**2,0,(.37,.37)), 'f4':(lambda x:abs(x-.37),0,(.37,.37)),
 'f5':(lambda x:(x-.37)**4,0,(.37,.37)),
 'f6':(lambda x:max(abs(x-.37)-.4,0)**2,0,(-.03,.77)),
 'f0':(lambda x:1,1,(-2,2)), 'edge':(lambda x:(x-2)**2,0,(2,2)),
 'g':(lambda x:min((x-1.2)**2,(x+.8)**2+.15),0,(1.2,1.2))}

def errors(x,fun,fstar,interval):
    return max(interval[0]-x,x-interval[1],0),fun(x)-fstar
