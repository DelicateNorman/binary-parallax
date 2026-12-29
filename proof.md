# Annual parallax with two competing binary fits

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions, 29 December 2026

### 1. Which periods most easily hide a parallax error?

Consider continuous astrometry in two sky coordinates over $[-T,T]$. The observer moves in a circle at unit angular frequency and the target is at the ecliptic pole. A unit parallax difference produces $P(t)=(\cos t,\sin t)$. Each fit allows a position, a proper motion and one projected Kepler orbit
$$
 B(t)=A\binom{\cos E-e}{\sqrt{1-e^2}\sin E},\qquad
 E-e\sin E=\omega t+\phi ,
$$
with $0\le e<1$, any phase and any real two-by-two matrix $A$. The singular values represent the angular scale and the scale times the absolute cosine of the inclination. We use the linear tangent-plane model, with unrestricted scale relative to the parallax difference. A zero orbit is allowed. Each angular frequency must satisfy
$$
 3/4\le\omega\le5/4,\qquad T|\omega-1|\ge d>0.
$$
Thus $d$ excludes periods too close to a year, as measured by accumulated phase slip over half the survey. For $T\ge4d$ set
$$
 R_T(d)=\inf_{a,b,B_1,B_2}
 \frac{1}{2T}\int_{-T}^T
 |P(t)-a-bt-B_1(t)+B_2(t)|^2\,dt ,
 \quad a,b\in\mathbb R^2.
$$
The orbits can be different in the two fits. This is the worst-case **squared** separation per unit squared parallax error.

Let $s(x)=\sin(x)/x$, continued at zero, and put
$$
 G(x)=s(x)^2+3s'(x)^2,\qquad
 H(x)=\frac{2s(x)^2}{1+s(2x)} .
$$
We ask whether for every $d>0$
$$
 \lim_{T\to\infty}R_T(d)
 =1-\max_{x\ge d}\max\{G(x),H(x)\}. \tag{1}
$$
The candidates correspond to two offsets that coalesce on one side of annual frequency or straddle it symmetrically. We prove (1) for all sufficiently small and all sufficiently large $d$, and for an explicit intermediate interval on which only the symmetric pair wins. The general case is open here.

### 2. Reduction to two frequencies

With normalized Lebesgue measure on $[-1,1]$, project the constant 1 onto the span of $\exp(ixu),\exp(iyu)$. Its squared projected norm for $x\ne y$ is
$$
 F(x,y)=\frac{s(x)^2+s(y)^2-2s(x-y)s(x)s(y)}{1-s(x-y)^2}.
$$
This follows by inverting the two-by-two Gram matrix. We extend $F$ to $x=y$ by taking the span of $\exp(ixu)$ and $iu\exp(ixu)$ there. The divided difference of the original basis has this limit, giving
$$
 F(x,x)=G(x),\quad F(x,-x)=H(x)\ (x\ne0),\qquad
 M(d)=\max_{|x|,|y|\ge d}F(x,y).
$$
Equal offsets in this definition can always be approximated by distinct admissible offsets. At an exact coincidence the physical fit may have only one frequency.

For clarity, $M$ exists, is continuous and satisfies $0<M(d)<1$. If both offsets escape to infinity then $F\to0$. This follows directly away from the diagonal, and near it from the divided difference and decay of $s,s'$. If only one escapes with the other bounded, the limiting value along a convergent subsequence is $s(x)^2$ for the remaining offset $x$. The largest such value can be strictly improved by adding a second finite frequency. Indeed the Fourier transform of the nonzero projection residual is entire and cannot vanish throughout an open interval. These arguments give compactness of maximizing sequences. Independence of exponential polynomials gives strict inequality from 1. Upper semicontinuity in $d$ follows by the same compactness argument, using fixed feasible pairs with strict slack to exclude escape. Lower semicontinuity follows by moving boundary points slightly outward.

**Theorem.** With $L=35\pi/6$ and $\alpha=1-L/T$, whenever $T>L$ and $T\ge4d$,
$$
 R_T(d)\ \ge\ \alpha[1-M(\alpha d)] . \tag{2}
$$
For fixed $d$ and all sufficiently large $T$,
$$
 R_T(d)\ \le\ 1-M(d). \tag{3}
$$
Hence the limit always exists and equals $1-M(d)$. The same result holds even if each projected binary is enlarged to an arbitrary continuous vector function of the stated period.

For (3), identify the plane with $\mathbb C$. A circular orbit seen face on gives any complex multiple of $\exp(i\omega t)$. Take $\omega=1+x/T,1+y/T$, divide by $\exp(it)$, then scale $t=Tu$. A maximizing pair fits strictly within the outer band for large $T$, including nearby approximants to a diagonal pair.

### 3. A nonnegative window that rejects all higher harmonics

Dropping the other harmonics on a finite interval without a bound on orbital amplitude could give an uncontrolled error. We instead construct a short weighted average that isolates exactly what can imitate the annual signal.

For either frequency write $p=2\pi/\omega$ and $\delta=1-\omega$. Normalize the following weight to unit integral on $[-p,p]$ and set it to zero elsewhere:
$$
 w_\omega(v)\ \propto\
 \frac{\sin(\delta(p-|v|))}{\delta},
$$
using the continuous value at zero detuning. This weight is nonnegative since $|\delta|p\le2\pi/3$. It comes from convolving two indicators of $[-p/2,p/2]$ modulated respectively by $\exp(i\delta v)$ and $\exp(-i\delta v)$. Hence with $\widehat w(z)=\int e^{izv}w(v)\,dv$,
$$
 \widehat w_\omega(z)=
 \frac{s((z-\delta)p/2)s((z+\delta)p/2)}{s(\delta p/2)^2}.
$$
At $z=n\omega-1$, the second factor in the numerator vanishes for every integer $n\ne1$. In particular the transform vanishes at $-1$.

Convolve both normalized weights with each other and with the uniform density on $[-\pi/2,\pi/2]$ to get $w$. Its support lies in $[-L,L]$. Its transform has a double zero or higher at $-1$ and vanishes at 2. In $L^2(w\,dv)$ the functions $e^{iv}$ and $e^{-iv}$ are orthonormal. For the real two-vector residual $r$ in Section 1, Bessel's inequality gives
$$
 \int |r(t+v)|^2w(v)\,dv\ \ge\
 2\left|\int r(t+v)e^{-iv}w(v)\,dv\right|^2 .
$$
The two coefficients are conjugates component by component. On the right, position and proper motion disappear. Each orbital term leaves only a constant complex vector times $\exp(i\omega t)$, by the stated Fourier zeros and uniform approximation by trigonometric polynomials. The annual term leaves $(1,-i)e^{it}/2$, whose coefficient has squared norm $1/2$.

Integrate over $|t|\le T-L$. The left integral is bounded above by the total unweighted residual energy on $[-T,T]$. Allow arbitrary complex vectors on the two surviving frequencies on the right. Rescaling the shortened interval gives offsets of magnitude at least $\alpha d$, so the projection bound proves (2). This uses neither a bound on the two matrices nor a lower bound on the distance between the two fitted frequencies.

### 4. Narrow exclusions

For all sufficiently small $d$ the maximum is $G(d)$. Thus
$$
 1-M(d)=d^4/45-4d^6/1575+O(d^8).
$$
In fact along every joint limit $T\to\infty,\ d\downarrow0$,
$$
 R_T(d)\sim d^4/45 .
$$

To locate the maximizers, put $D=1-F$. Its numerator before cancelling $1-s(x-y)^2$ is the Gram determinant of the three frequencies $0,x,y$. The determinant is analytic and nonnegative and vanishes if any two frequencies agree. It is divisible near zero by $x^2y^2(x-y)^2$, by Taylor division along each line, extending the zeros of the successive quotients by continuity. Its homogeneous term of degree six is $x^2y^2(x-y)^2/135$. Since $1-s(z)^2\sim z^2/3$,
$$
 D(x,y)=x^2y^2 K(x,y),\qquad K(0,0)=1/45
$$
with $K$ analytic. Therefore in a sufficiently small box, in each sign sector, $D$ increases strictly with either absolute offset while the other is nonzero. For instance the derivative in $|x|$ has the sign of $2K+xK_x$.

No maximizing sequence as $d\downarrow0$ can stay outside that box. Since $G(d)\to1$, one offset must tend to zero along a subsequence, by compactness away from zero as in Section 2. Write it as $x$, with $|y|$ bounded away from zero. For $u\in[-1,1]$, the squared distance of $1$ from the span at $x,y$, divided by $x^2$, equals the squared distance of $(1-e^{ixu})/x$ from the same span. For finite limiting $y\ne0$ this tends to a strictly positive value by independence of $1,iu,e^{iyu}$. For $|y|\to\infty$ the limit is $1/3$ by oscillatory cancellation. Either contradicts the feasible $D(d,d)=O(d^4)$ since $|x|\ge d$.

The only choices left up to signs and ordering are $(d,d)$ and $(d,-d)$. Expansion gives
$$
 1-H(d)=d^4/45+4d^6/945+O(d^8),
$$
so the coalescing pair wins. The upper construction at $(d,d)$ requires only $d<T/4$ to allow distinct approximants. Combining with (2) proves the joint equivalent.

### 5. Wide exclusions

For all sufficiently large $d$,
$$
 M(d)=\max_{x\ge d}G(x)\sim 3/d^2 .
$$
A multiple of $\pi$ in $[d,d+\pi]$ gives $M(d)\ge3/(d+\pi)^2$. If $|x-y|\to\infty$, then $d^2F\le2+o(1)$ since $|s(x)|,|s(y)|\le1/d$. Hence a sequence of maximizers as $d\to\infty$ has bounded separation. By symmetry write $x=m+h,y=m-h$ with $m\ge d$ and bounded $h\ge0$.

Resolve into the sum and difference of the two exponentials:
$$
 F(m+h,m-h)=\frac{(s(m+h)+s(m-h))^2}{2(1+s(2h))}
 +\frac{(s(m+h)-s(m-h))^2}{2(1-s(2h))}.
$$
Cancel the removable factors of $h$ in the second term. Uniformly on compact $h$ intervals,
$$
 m^2 F(m+h,m-h)=A(h)\sin^2m+B(h)\cos^2m+O(1/m),
$$
$$
 A(h)=\frac{2\cos^2h}{1+s(2h)},\qquad
 B(h)=\frac{2\sin^2h}{1-s(2h)} .
$$
This holds also after differentiation in $h^2$ near zero. Indeed $ms(m\pm h)=\sin(m\pm h)/(1\pm h/m)$, so after cancellation the even expression is analytic near zero in $h^2,1/m$ with bounded phase parameters.

Here $A\le2/(1-1/\pi)<3$ and $B(0)=3$. For $h>0$ we have $B(h)<3$, equivalently $2+\cos t>3s(t)$ for $t=2h>0$. For $t\ge\pi$ use $3/t<1$. For $0<t<\pi$ the derivative of $t(2+\cos t)-3\sin t$ is $2(1-\cos t)-t\sin t>0$, by $\tan(t/2)>t/2$.

It follows that $d^2M(d)\to3$ and that along maximizing sequences $h\to0$ and $\cos^2m\to1$. Since $B(h)=3-2h^2/5+O(h^4)$, the derivative in $h^2$ of the scaled score tends to $-2/5$, uniformly from 0 to the maximizing $h^2$. Any positive maximizing $h$ could therefore be replaced by zero at the same feasible midpoint to increase the score. This proves the asserted eventual equality.

### 6. A plateau from opposite offsets

Let $\xi$ be the unique critical point of $H$ on $[4.5,4.7]$. We obtain
$$
 \begin{split}
  4.6015916319531293&<\xi<4.6015916319531294,\\
  0.0911216960&<H(\xi)<0.0911216961 .
 \end{split}
$$
For **every** $3.9\le d\le\xi$, $M(d)=H(\xi)$ and the only maximizing pair up to order is $\xi,-\xi$. This includes a genuine change of optimal geometry from Section 4.

It suffices to certify the maximum at $d=3.9$. By symmetry consider $F(x,\pm y)$ for $3.9\le x\le y$. In either sector, if the two signed offsets have separation $z>1$,
$$
 F\le\frac{x^{-2}+y^{-2}}{1-1/z}.
$$
For $x\le10,\ y\ge20$ this is below $0.08$. For $x\ge10,\ z\ge2$ it is at most $0.04$. For $x\ge10,\ z\le2$ the offsets have the same sign. Use the formula in Section 5 with $|h|\le1$. Here $s(2h)\ge0$ and
$$
 1-s(2h)\ge h^2(2/3-2h^2/15)
$$
by the alternating series. The divided difference of $s$ on $[x,y]$ has absolute value at most $1.1/x$ by the derivative bound. Thus $F\le(2+15(1.1)^2/4)/x^2<0.07$.

The remaining compact check is implemented by **plateau.py** with Arb real balls. Its procedure is as follows.

1. For opposite offsets, inside the square $[4.5,4.7]^2$ use $m=(x+y)/2,\ h=(x-y)/2,\ c=s(2m)$. At fixed $m$, writing $a=s(m+h), b=s(m-h)$ with primes denoting the derivatives of $s$ at their respective arguments, the second $h$ derivative is
$$
 \frac{2}{1-c^2}
 [a'^2+b'^2+aa''+bb''-c(a''b-2a'b'+ab'')] .
$$
It is strictly negative throughout the square by direct enclosure. Evenness gives the maximum at $h=0$. The check also proves $H''<0$ on this interval, with opposite signs of $H'$ at the displayed endpoints bracketing $\xi$, and encloses $H$ there.
2. Start either sign on $[3.9,10]\times[3.9,20]$. Discard boxes entirely in $x>y$ or contained in the preceding opposite-sign square. Bisect a longest edge until the upper bound for $F$ is strictly below $0.09112169$ on every remaining box. Failure by depth 60 stops the check.
3. For same-sign offsets with $|h|<1$ use the preceding lower bound on $1-s(2h)$ and the identity
$$
 \frac{s(m+h)-s(m-h)}{2h}
 =\frac{m\cos m\,s(h)-\sin m\cos h}{xy}.
$$
All other boxes use the original quotient when it gives a finite bound. Every inconclusive box is split, including 42 boxes with uncertain divisions. The two searches visit 4347 and 665 boxes respectively in the recorded run.

### 7. A necessary condition for other maximizers

At an interior maximizer with $x>y$, let the projection be $a e^{ixu}+b e^{iyu}$ with real coefficients, and let $r$ be its residual from 1. Both coefficients are nonzero by the strict improvement over one frequency. Stationarity and the normal equations give orthogonality to $e^{ixu},ue^{ixu}$ and their counterparts at $y$. In fact the correlations with $ue^{ixu}$ and $ue^{iyu}$ are purely imaginary by conjugate symmetry, and stationarity forces those imaginary parts to vanish.

Put $X=ax,Y=by,\ h=(x-y)/2,\ c=s(2h),\ p=s'(2h)$. Integrate $r'(u)$ against $e^{-ixu}$ and $ue^{-ixu}$ by parts on $[-1,1]$, and similarly at $y$. The boundary equations are
$$
 \begin{split}
 e^{-ix}r(1)&=Yp-i(X+Yc),\\
 e^{-iy}r(1)&=-Xp-i(Y+Xc).
 \end{split}
$$
Equality of squared moduli yields $(X^2-Y^2)(1-c^2-p^2)=0$. The second factor is positive since $G(2h)=c^2+3p^2<1$. Multiplying the first equation by $e^{ih}$ and the second by $e^{-ih}$ gives
$$
 \begin{array}{ll}
 X=Y: & \cos h(1-c)+2h\sin h=0,\\
 X=-Y: & 2h\cos h-\sin h(1+c)=0 .
 \end{array}
$$
In particular $x-y>\pi$. The first equation has no root on $(0,\pi/2]$. For $0<h<\pi/2$ the second would require
$\tan h-h=h(1-s(h)^2)$, but the left side exceeds $h^3/3$ by integration of $\tan^2h$, and the right side is smaller by $s(h)>1-h^2/6$. The endpoint fails directly.

These conditions do not cover maxima constrained by $|x|=d$ or $|y|=d$. To settle (1) it remains to bound $F$ for all admissible pairs by the larger of the two one-variable maxima, or certify one strict violation. Neither a search over finite grids nor a proof restricted to stationary points in the interior suffices.

### 8. Physical context

Butkevich [1, Eq. (29)] derives the sinc correlations of circular orbital motion with annual parallax. Penoyre, Belokurov and Evans [2, Section 4.3] study biases in fitted parallaxes from binaries. Here both competing fits have a free orbit. The quantity in (1) describes the least remaining astrometric separation under a period exclusion. It assumes ideal continuous coverage, circular motion of the observer and a polar target. It gives no detection threshold for a particular scanning law or noise model.

1. A. G. Butkevich, [Astrometric detectability of systems with unseen companions: effects of the Earth orbital motion](https://arxiv.org/abs/1709.00290v2), MNRAS **476** (2018).
2. Z. Penoyre, V. Belokurov and N. W. Evans, [Astrometric identification of nearby binary stars I: Predicted astrometric signals](https://arxiv.org/abs/2111.10380v3), MNRAS **513** (2022).
