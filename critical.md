# Explicit bounds as the density approaches the fixation threshold

Use $R_d$, $\rho$, $B$ and the weight estimate (3) from [the proof](weighted.md). Use $K_\lambda$ from the same proof and put

$$
\Delta=\rho-\zeta,\qquad
q=\frac{B(\rho)}{\rho}
 =\frac{K_\lambda}{K_\lambda+\lambda(1-\rho)}.
$$

Here $\rho$ and $q$ depend on dimension and sleep rate. For fixed $\lambda>0$ the two bounds are

$$
\limsup_{\zeta\uparrow\rho}
\frac{R_1(\zeta)}{\Delta^{3/2}}
\le\frac{4\sqrt q}{\sqrt{3\rho}},
\qquad
\limsup_{\zeta\uparrow\rho}
\frac{R_2(\zeta)}{\Delta}\le\pi q .
\tag{8}
$$

The time limit in $R_d$ is taken first. The same inequalities hold if the event used to define that rate is $T_0>t$.

## 1. Choice of initial profile

Put $W=\int w$, $V=\int w^2$. Choose

$$
f=\zeta+\Delta\,\frac{4W}{(4-d)V}w,\qquad M=\max f.
$$

Then $G=dW\Delta/(4-d)$ and, by Taylor expansion of the Poisson entropy for a fixed bounded weight,

$$
H=\frac{8 W^2}{\rho(4-d)^2V}\Delta^2+O_w(\Delta^3).
$$

Since $M\to\rho$, (1)–(3) give

$$
\limsup_{\zeta\uparrow\rho}\frac{R_d(\zeta)}{\Delta^{2-d/2}}
\le
\frac{8}{\rho(4-d)^2}
\left(\frac{4-d}{d}\right)^{d/2}
B(\rho)^{d/2}\,
\frac{W^{2-d/2}D^{d/2}}{V}.
\tag{9}
$$

A smaller upper bound for the homogeneous active current near $\rho$ would improve (9) directly by replacing $B(\rho)$ with $\limsup_{M\downarrow\rho}A(M)$.

## 2. A tent on the line and a logarithmic weight in the plane

For $d=1$ take $w(x)=(1-|x|)_+$. Then $W=1$, $V=2/3$, and (2) holds with $D=1$. The only positive term of $(I-P)w_L$ is $1/L$ at zero. This proves the first inequality of (8).

For $d=2$, fix $a>0$ and use

$$
w_a(x)=\frac12\left(\log\frac{1+a^2}{|x|^2+a^2}\right)_+ .
$$

Write $\mathcal L$ for the Euclidean Laplacian. Inside the unit disc,
$-\mathcal L w_a=2a^2/(|x|^2+a^2)^2$. For the lattice calculation extend the logarithm smoothly through the edge of the disc by dropping the positive part. At an interior site this can only increase $(I-P)w_{a,L}$, since some neighbouring values might decrease. At exterior or boundary sites the original expression is nonpositive. Taylor expansion on the closed disc using the smooth extension therefore proves (2) with

$$
D_a=\frac14\int_{|x|<1}\frac{2a^2}{(|x|^2+a^2)^2}\,dx
=\frac{\pi}{2(1+a^2)} .
$$

Here the factor $1/4$ comes from the four neighbours and the unit total jump rate. As $a\downarrow0$, $w_a$ increases to $\log(1/|x|)$ inside the disc. Polar integration gives

$$
W\longrightarrow 2\pi\int_0^1 r\log(1/r)\,dr=\pi/2,
\qquad
V\longrightarrow 2\pi\int_0^1 r\log^2(1/r)\,dr=\pi/2 .
$$

Let $a\downarrow0$ after taking the two limits in (9). This proves the second inequality of (8).

## 3. What is optimized here?

The geometric factors in (9) are optimal within the following restricted estimate. Use a fixed nonnegative smooth compactly supported weight $w$, a fixed continuous bounded compactly supported nonnegative tilt $v$ with $f=\zeta+\Delta v$, and the explicit current bound $B$ in (3). These restrictions concern the proof method only.

Indeed $G=\Delta(\int wv-W)$, and $H/\Delta^2\to\int v^2/(2\rho)$. At fixed $s=\int wv>W$, Cauchy–Schwarz minimizes $\int v^2$ at $v=(s/V)w$. Minimizing $s^2/(s-W)^{d/2}$ gives $s=4W/(4-d)$, as in §1. For smooth weights the exact limit in (2) is

$$
D=\frac1{2d}\int(-\mathcal L w)_+ ,
$$

by Taylor expansion and Riemann sums.

In one dimension let $H_*=\max w$, $p=\max w'$ and $r=-\min w'$. The total negative variation of $w'$ is $2D$. It equals the total positive variation, so $p+r\le 2D$ regardless of the order of the extrema. For $0<t<H_*$ let $F(t)=|\{w>t\}|$. For two levels $t_1<t_2$ in this interval, the ascent to a maximum and the descent from it contribute disjoint lengths at least $(t_2-t_1)/p$ and $(t_2-t_1)/r$ to the band. Hence

$$
F(t)=\frac2D(H_*-t)+g(t)
$$

with $g$ nonnegative and nonincreasing. Since $2\int_0^{H_*}t g(t)\,dt\le H_*\int_0^{H_*}g(t)\,dt$, the layer-cake formulas give

$$
W\ge H_*^2/D,\qquad V\le H_*W-H_*^3/(3D)
\le \tfrac23 W^{3/2}\sqrt D .
$$

This recovers the tent's geometric factor.

In dimension two take the same distribution function $F$. At a positive regular level with $F(t)>0$, surface integration over $\{w=t\}$ gives

$$
-F'(t)=\int\frac{d\ell}{|\nabla w|},\qquad
\int |\nabla w|\,d\ell=\int_{\{w>t\}}-\mathcal L w\le 4D.
$$

The first formula follows by moving the compact regular level along the field $\nabla w/|\nabla w|^2$. The second is the divergence theorem. The planar isoperimetric inequality and Cauchy–Schwarz now give $4\pi F(t)\le -4D F'(t)$. By Sard's theorem this holds almost everywhere in the indicated interval. The distributional measure $-dF$ is positive, so any singular part only helps in the integrated inequality

$$
W=\int_0^\infty t\,(-dF(t))\ge
\frac{\pi}{D}\int_0^\infty tF(t)\,dt
=\frac{\pi V}{2D}.
$$

This recovers the limiting logarithmic factor.

For sharpness inside the smooth class, convolve the tent or each fixed $w_a$ with nonnegative smooth compactly supported approximate identities. Their integrals and squared integrals converge to those used in §2. For the tent, the distributional negative second derivative has positive part of mass two. For $w_a$, the distributional negative Laplacian has the positive interior density in §2 and a negative boundary measure from the outward normal derivative. Thus convolution gives smooth weights with $D$ no larger than the corresponding values in §2. The lower bounds just proved and the indicated limits establish the claimed infima. No optimality for the actual stochastic rate follows.

## 4. A link with the critical stationary-state question

Let $A_+=\limsup_{M\downarrow\rho} A(M)$. If $A_+>0$, there exists a stationary translation-invariant law of deterministic spatial density **exactly** $\rho$, finite second moment and mean activity at least $A_+$. In particular, if no such active law exists at criticality, the bounds (8) strengthen to
$$
R_1(\zeta)=o(\Delta^{3/2})\qquad\text{and}\qquad
R_2(\zeta)=o(\Delta)
$$
in the respective dimensions. This is a conditional statement. We do not assume the answer to the critical existence question. The subsequent [planar proof](plane/README.md) gives $r_2(\zeta)=0$ unconditionally. The [line supplement](line/README.md) strengthens the conditional conclusion to all fixed subcritical densities.

To prove this choose $M_i\downarrow\rho$ with $A(M_i)\to A_+$. For each $i$ take a stationary time-average limit at $M_i$ along times realizing $A(M_i)$. By [the stationary-limit argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/invariant.md), its active mean is $A(M_i)$ and the active second moment is at most $(1+M_i)A(M_i)$. The corresponding total second moments are uniformly bounded since at most one sleeper is present. Pass to a local weak subsequential limit. The local continuity argument in that reference gives stationarity, uniform integrability transfers both first moments and truncation gives
$$
\mathbb E\eta_0=\rho,\qquad
\mathbb E X_0=A_+,\qquad
\mathbb E X_0^2\le(1+\rho)A_+ .
$$
Now [condition on spatial density](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/density.md) $m$. The conditional measures are stationary, with activity $a_m=0$ for $m<\rho$, and the identity (6) there gives $\mathbb E[(m-\rho)a_m]\le0$. The integrand is nonnegative, so all positive mean activity comes from $m=\rho$. If $A_+>0$ this event has positive probability and its conditional activity is at least $A_+$. If $A_+=0$ use (9) with $A_+$ in place of $B(\rho)$, as noted in §1. This proves both implications.
