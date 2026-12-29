"""Rigorous interval verification on the transition plateau. Python-flint / Arb."""
from flint import arb, ctx
from fractions import Fraction as Q
ctx.prec=92
def require(x):
    if not x: raise ArithmeticError("uncertified bound")
def box(a,b):
    return arb(str(a)).union(arb(str(b)))
def f(x): return x.sinc()
def p(x): return (x.cos()-f(x))/x
def q(x): return -f(x)-2*p(x)/x
def H(x): return 2*f(x)**2/(1+f(2*x))
def Hd(x): return 4*f(x)*(p(x)*(1+f(2*x))-f(x)*p(2*x))/(1+f(2*x))**2
def Hdd(x):
    y=2*x
    B=1+f(y)
    W=p(x)*B-f(x)*p(y)
    Wd=q(x)*B+p(x)*p(y)-2*f(x)*q(y)
    return 4*((p(x)*W+f(x)*Wd)*B-4*f(x)*W*p(y))/B**3
def local():
    # At fixed midpoint m, second derivative in h for F(m+h,-m+h).
    x=box(Q(9,2),Q(47,10))
    c=f(2*x)
    # both m+h, m-h belong to the same box
    U=4*(p(x)**2+f(x)*q(x)-c*(q(x)*f(x)-p(x)**2))/(1-c*c)
    require(U<0 and Hdd(x)<0)
    print("opposite local curvature bounds",U.upper(),Hdd(x).upper())
    a=arb('4.6015916319531293')
    b=arb('4.6015916319531294')
    require(Hd(a)>0 and Hd(b)<0 and H(a)>arb('0.09112169'))
    peak=H(a.union(b))
    require(peak>arb("0.0911216960") and peak<arb("0.0911216961"))
    print('unique peak inside [4.6015916319531293,4.6015916319531294]',peak)
def score(x,y,sign):
    a,b=f(x),f(y)
    h=(x-y)/2
    if sign==1 and abs(h)<1:
        m=(x+y)/2
        # Difference divided by x-y. Removable singularity already cancelled.
        D=(m*m.cos()*f(h)-m.sin()*h.cos())/(x*y)
        u=2*(1+f(2*h))
        v=arb(2)/3-2*h*h/15
        if not (u>0 and v>0):return None
        return (a+b)**2/u+2*D**2/v
    c=f(x-sign*y)
    if not (1-c*c>0):return None
    return (a*a+b*b-2*a*b*c)/(1-c*c)
def verify(sign,threshold):
    d=Q(39,10)
    queue=[(d,Q(10),d,Q(20),0)]
    count=maxdepth=uncertain=0
    while queue:
        a,b,c,e,n=queue.pop()
        count+=1
        maxdepth=max(maxdepth,n)
        if a>e:continue
        if sign==-1 and min(a,c)>=Q(9,2) and max(b,e)<=Q(47,10):continue
        bound=score(box(a,b),box(c,e),sign)
        if bound is None or not bound.is_finite():uncertain+=1
        elif bound<threshold:continue
        if n>=60:raise ArithmeticError((sign,a,b,c,e))
        if b-a>=e-c:
            mid=(a+b)/2
            queue.extend([(a,mid,c,e,n+1),(mid,b,c,e,n+1)])
        else:
            mid=(c+e)/2
            queue.extend([(a,b,c,mid,n+1),(a,b,mid,e,n+1)])
    print('sector',sign,'boxes',count,'depth',maxdepth,'uncertain divisions split',uncertain)
if __name__=='__main__':
    local()
    for sign in [1,-1]:verify(sign,arb('0.09112169'))
    for sign in [1,-1]:
        try:verify(sign,arb('0.08'))
        except ArithmeticError:print("false sector bound rejected",sign)
        else:raise ArithmeticError("false bound accepted")
