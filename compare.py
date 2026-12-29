"""Compare a proposed rational pair to both envelopes. See README for usage."""
from fractions import Fraction as Q
from flint import arb,ctx
import sys
ctx.prec=128
def g(x):
    return x.sinc()**2+3*((x.cos()-x.sinc())/x)**2
def h(x):
    return 2*x.sinc()**2/(1+(2*x).sinc())
def score(x,y):
    a,b,c=x.sinc(),y.sinc(),(x-y).sinc()
    return a*a+(b-c*a)**2/(1-c*c)
def point(x):return arb(str(x))
def certify(d,t,branches=(g,h)):
    # At x>=1, G <= 13/x^2, H <= 4/x^2.
    if not (d>0 and t>0): raise ValueError("positive inputs required")
    b=max(d,Q(1))
    for _ in range(200):
        if 13 < t*point(b)**2:break
        b*=2
    else:return False
    todo=[(d,b,0)]
    count=0
    while todo:
        a,b,n=todo.pop()
        count+=1
        z=point(a).union(point(b))
        if all(fn(z)<t for fn in branches):continue
        m=(a+b)/2
        if n>=60 or count>500000 or any(fn(point(m))>t for fn in branches):
            return False
        todo.extend([(a,m,n+1),(m,b,n+1)])
    return True
def compare(d,x,y):
    if min(abs(x),abs(y))<d or d<=0 or abs(x)==abs(y):
        raise ValueError("need positive d and distinct admissible absolute offsets")
    t=score(point(x),point(y))
    if not (t>0 and t<1):return False
    return certify(d,t)
def samples():
    if not certify(Q(39,10),arb('0.091'),(g,)):
        raise ArithmeticError("G bound failed")
    if certify(Q(39,10),arb('0.091'),(h,)):
        raise ArithmeticError("invalid H bound accepted")
    if not certify(Q(39,10),arb('0.09113')):
        raise ArithmeticError("coarse upper envelope failed")
    for d,x,y in [(1,1,2),(4,4,-5),(7,8,9)]:
        if compare(Q(d),Q(x),Q(y)):raise ArithmeticError("false separation")
    for d,x,y in [(0,1,2),(4,3,5),(2,-3,3)]:
        try:compare(Q(d),Q(x),Q(y))
        except ValueError:continue
        raise ArithmeticError("invalid input accepted")
    print("d=3.9, G < 0.091, G,H < 0.09113. Lower false bound and six bad pairs rejected.")
if __name__=='__main__':
    if len(sys.argv)==1:samples()
    elif len(sys.argv)==4:
        if compare(*(Q(s) for s in sys.argv[1:])):
            print("Strict violation of the proposed formula certified.")
        else:sys.exit("No strict violation certified. Inconclusive or nonviolating.")
    else:sys.exit("Usage: python3 compare.py d x y")
