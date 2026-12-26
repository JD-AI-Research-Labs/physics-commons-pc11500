# An upper bound for the late-activity probability

For the symmetric Poisson model on the line with $0<\zeta<\rho$, write

$$
L(\zeta)=\liminf_{t\to\infty}
\frac{-\log\Pr_\zeta(T_0>t)}{t^{1/3}} .
$$

We show that $L(\zeta)>0$ throughout that range. We also obtain

$$
\liminf_{\zeta\downarrow0}\frac{L(\zeta)}{\log^{2/3}(1/\zeta)}
\ge 3(c_*/4)^{1/3},
\qquad
c_*=\frac{\pi^2}{128(1+2\log 2)}
\left(\frac{\lambda}{1+\lambda}\right)^2 .
\tag{24}
$$

The first estimate uses [Shmalo's cut argument](cuts.md) with full attribution there. The second uses a separate direct bound at low density. The catalogue already describes the connection between cuts and elapsed time. The quantitative small-density estimate uses the dependence on the number of particles in a finite surviving system.

## 1. Localization

It suffices to work first in a finite killed interval containing $[-r-1,r+1]$. If there is a cut on each side of zero among the nearest $r$ edges, some interval $J\subset[-r,r]$ containing zero has both its boundary edges uncrossed for the entire evolution. If the origin is ever active after time $t$, the finite system inside $J$ must have survived until $t$. It evolves without exits or imports in that event.

For each fixed $J$ the event is bounded using the ordinary law on the whole line started only from the particles in $J$. Indeed one may use common site clocks inside until the first crossing of a boundary edge. We then drop the restriction that the isolated process stays in $J$. This bound avoids conditioning any trajectories on the cuts. Let $K_J$ be the initial count inside $J$, Poisson of mean $\zeta |J|$. For any $0<c<c_*$ the [uniform estimate for a finite group](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/lower.md#3-restarting) gives

$$
\begin{aligned}
\Pr_\zeta(T_0>t)
\ \le\ &C_0 e^{-c_0 r}
 + C_1 r^2 e^{-c_1 t}\\
 &+\sum_{J\subset[-r,r],\,0\in J}
  \mathbb E\left[\mathbf1_{\{K_J\ge k_0\}}
  \exp(C K_J-ct/K_J^2)\right].
\end{aligned}
\tag{25}
$$

The sum is over intervals, with the integrand defined as zero at $K_J=0$. The first term uses (23) on both sides. For the other terms, the proof of (4) of the cited estimate uses the worst starting state with $k$ particles. With $r$ there set to $p/2$ and $s$ to $\pi/4$, its block lengths are $O_\lambda(k^3)$ and the per-time exponent times $k^2$ has lower limit at least $c_*$. Hence for all $k\ge k_0(c,\lambda)$ the displayed form $\exp(Ck-ct/k^2)$ follows by restarting on whole blocks, losing at most $Ck$ in the exponent for the discarded fraction of a block. For the finitely many $1\le k<k_0$ use the fixed-size exponential estimates there. Zero particles cannot survive. The bound holds on the line by passing from finite systems to each fixed observation window $[t,t']$ using local path convergence as in [the cut verification](cuts.md#3-physical-time), then letting $t'\to\infty$.

For any fixed subcritical $\zeta$, take $r=\lfloor\delta t^{1/3}\rfloor$ with small fixed $\delta>0$. The probability of $K_J>4r$ is exponentially small in $r$ uniformly over $J$ by a Poisson Chernoff bound since $\zeta<1$. Use the bound one on the conditional probability of survival on this event, before inserting the exponential estimate in (25). For $k_0\le K_J\le 4r$ the exponential is at most $\exp(4Cr-ct/(16r^2))$. Choose $\delta$ small enough to make this exponentially small in $t^{1/3}$. There are at most $(2r+1)^2$ possible intervals. Thus $L(\zeta)>0$.

## 2. Small density

For $\zeta\le p/2$, $p=\lambda/(1+\lambda)$, the first term of (25) can be taken with constants uniform in $\zeta$ directly from [the sleep-erasure estimate (3)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/lower.md#1-erasing-sleep-trials). Indeed consider the connected component of zero made of edges crossed in the finite stabilization, ignoring jumps to the sink. If there is a missing cut on one side, this component spans at least $r$ edges. For any proposed component interval $J$ of length $l\ge r+1$, every site was visited. No exterior particles entered it. Run the isolated killed process in $J$ with the same clocks until any crossing between $J$ and the remaining system. At an outer endpoint of the entire finite box killing agrees in both processes. Thus this event implies coverage in the isolated process. By a Poisson tail the chance $K_J>3pl/4$ is at most $C e^{-c' l}$ uniformly. Conditional on any smaller positive count and any initial placement, (3) bounds the probability of coverage by $\exp[-lD(3p/4\Vert p)]$. With zero count there is no coverage. There are at most $l$ possible placements of $J$ for each $l$. Summation proves the required uniform cut bound.

Put $u=\log(1/\zeta)$, fix $0<\epsilon<1$ and write $v=(1-\epsilon)u$. For all $k>0$,

$$
vk+ct/k^2\ge 3(c/4)^{1/3}v^{2/3}t^{1/3}
$$

by minimization over real $k$. Applying this to (25) and bounding the remaining Poisson moment gives for each interval an upper bound

$$
\exp\left[-3(c/4)^{1/3}v^{2/3}t^{1/3}
 + (2r+1)e^C\zeta^\epsilon\right].
$$

Choose $r=\lceil B u^{2/3}t^{1/3}\rceil$ with $c_0B>3(c_*/4)^{1/3}$. The constants of the finite-group bound are independent of $\zeta$. Take $t\to\infty$ first so the polynomial factors vanish in the rate. Then send $\zeta\downarrow0$, removing the last exponential correction after normalization by $u^{2/3}t^{1/3}$. Finally let $\epsilon\downarrow0$ and $c\uparrow c_*$. This proves (24).
