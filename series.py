"""Exact independent checks of the narrow and wide limits."""
import sympy as s
x,y,t=s.symbols('x y t')
def require(x):
    if not x:raise ArithmeticError("series mismatch")
def avg(k):return s.Rational(0) if k%2 else s.Rational(1,k+1)
# Power series for average exp(i*x*u), u uniform in [-1,1].
def a(x):return sum(avg(i)*(s.I*x)**i/s.factorial(i) for i in range(11))
w=[0,x,y]
matrix=s.Matrix(3,3,lambda i,j:a(t*(w[i]-w[j])))
det=s.series(matrix.det(),t,0,7).removeO()
require(s.expand(det-t**6*x**2*y**2*(x-y)**2/135)==0)
print('Gram determinant leading term',s.factor(det))
for name,term,wanted in [
    ('1-G',1-a(x)**2-3*s.diff(a(x),x)**2,x**4/45-4*x**6/1575),
    ('1-H',1-2*a(x)**2/(1+a(2*x)),x**4/45+4*x**6/945),
    ('B',2*s.sin(x)**2/(1-a(2*x)),3-2*x**2/5)]:
    small=s.series(term,x,0,s.degree(wanted,x)+1).removeO()
    require(s.expand(small-wanted)==0)
    print(name,small)
