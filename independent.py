"""Numerical diagnostics independent of interval boxes. Not a proof of the conjecture."""
import mpmath as mp
mp.mp.dps=85
expect=mp.mpf('1e-58')
def require(cond):
    if not cond:raise ArithmeticError("diagnostic failed")
def mean(f):return mp.quad(f,[-1,1])/2
def kernel(w):
    p=2*mp.pi/w
    d=1-w
    def weight(v):return mp.sin(d*(p-v))/d if d else p-v
    norm=mp.quad(weight,[0,p])
    def ft(z):return mp.quad(lambda v:mp.cos(z*v)*weight(v),[0,p])/norm
    def theory(z):
        return mp.sinc((z-d)*p/2)*mp.sinc((z+d)*p/2)/mp.sinc(d*p/2)**2
    worst=mp.mpf(0)
    for k in [-3,-2,-1,0,1,2,3,6,10]:
        z=w*k-1
        value=ft(z)
        worst=max(worst,abs(value-theory(z)))
        if k!=1:worst=max(worst,abs(value))
    require(worst<expect)
    return worst
def projection(x,y):
    x,y=mp.mpf(x),mp.mpf(y)
    s=mp.sinc
    D=(s(x)-s(x-y)*s(y))/(1-s(x-y)**2)
    E=(s(y)-s(x-y)*s(x))/(1-s(x-y)**2)
    # Orthogonalize by taking sum and difference of the basis.
    F=lambda u:mp.exp(1j*x*u)
    H=lambda u:mp.exp(1j*y*u)
    p=lambda u:F(u)+H(u)
    q=lambda u:F(u)-H(u)
    gain=sum(abs(mean(fn))**2/mean(lambda u:abs(fn(u))**2) for fn in (p,q))
    residual=mean(lambda u: abs(1-D*F(u)-E*H(u))**2)
    require(abs(gain+residual-1)<expect)
    require(abs(gain-D*s(x)-E*s(y))<expect)
    return gain
def tests():
    print('window maximum error',mp.nstr(max(kernel(mp.mpf(w)) for w in ['0.75','0.99','1','1.07','1.25']),5))
    for x,y in [('0.01','0.010001'),('0.01','-0.01'),('4','-4.6'),('7','7.000000001'),('8','-11')]:
        print('projection',x,y,mp.nstr(projection(x,y),21))
    # Compare an opposite-offset fit to an even real least-squares cosine fit.
    H=lambda x:mean(lambda u:mp.cos(x*u))**2/mean(lambda u:mp.cos(x*u)**2)
    def first_order(x):
        a=mean(lambda u:mp.cos(x*u))
        b=mean(lambda u:mp.cos(x*u)**2)
        return mean(lambda u:(b-a*mp.cos(x*u))*u*mp.sin(x*u))
    xi=mp.findroot(first_order,(mp.mpf('4.5'),mp.mpf('4.7')))
    require(mp.mpf('4.6015916319531293')<xi<mp.mpf('4.6015916319531294'))
    require(abs(projection(xi,-xi)-H(xi))<expect)
    print('cosine fit',mp.nstr(xi,29),mp.nstr(H(xi),29))
if __name__=='__main__':tests()
