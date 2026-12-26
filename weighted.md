# A weighted lower bound on late activity

Consider symmetric nearest-neighbour activated random walk on $\mathbb Z^d$, $d=1,2$, with jump rate one per active particle, sleep rate $\lambda>0$ when alone and immediate reactivation by arrivals. Write $\rho=\zeta_c(d,\lambda)$, $\eta_x$ for the total count and $X_x$ for the active count. The law $\Pr_\zeta$ starts from iid Poisson counts of mean $0<\zeta<\rho$, all active. Define

$$
R_d(\zeta)=\limsup_{t\to\infty}
\frac{-\log\Pr_\zeta(X_0(t)>0)}{t^{d/2}} .
$$

This also bounds the corresponding upper logarithmic rate for the last time $T_0$ of activity at zero since the local process is right continuous. We use a limsup to avoid assuming a sharp asymptotic.

## 1. Two inputs and a current bound

For homogeneous all-active Poisson input of any finite density $M>0$ let

$$
A(M)=\limsup_{t\to\infty}\frac1t\int_0^t\mathbb E_M X_0(s)\,ds .
$$

We use two estimates from [PC-11498](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/tree/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3).

1. For a side-$l$ cube $Q$ with jumps out killed, stabilize any deterministic active input. For every $b>\rho$, the probability of retaining more than $b l^d$ particles is at most $e^{-c_b l^d}$ for large $l$, uniformly in the input. This follows from [the upper tail in a cube, §4](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/wired.md#4-exponential-upper-tail-in-a-cube) and [the signed-input lemma](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/all-dimensions.md#signed-input-on-a-killed-graph). For an ordinary legal stabilization the final single sleepers are exactly the vertices with a last sleep instruction. The proof of the cube bound uses the arguments credited there to [Titov, PC-7383](https://github.com/OpenRSI-Foundation/physics-commons/issues/7501), [PC-10344](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) and Shmalo. In dimension one one may also use [Hoffman, Johnson and Junge, Theorem 8.4 and §§8.3.3–8.3.5](https://arxiv.org/pdf/2406.01731#page=61).
2. For homogeneous input the time-averaged second moment satisfies [equation (4)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/invariant.md). In formulas below write $\langle\cdot\rangle_t$ for expectation averaged from zero to $t$. Then
$$
\langle X_0^2\rangle_t\le (1+M)\langle X_0\rangle_t+o(1).
$$

Define the finite constant
$$
K_\lambda=\max_{j\in\mathbb Z,\,j\ge2}j(1-\lambda(j-2)).
$$
The quadratic has vertex $1+1/(2\lambda)$, so only two adjacent integers or the endpoint need be tried. In particular $K_\lambda=2$ for $\lambda\ge1/3$, since the difference from 2 is $(j-2)(1-\lambda j)$. Then
$$
A(M)\le B(M):=\frac M{1+\lambda(1-M)_+/K_\lambda}.
\tag{1}
$$

To prove this for $M<1$, use the identity for nonnegative integers
$$
\mathbf1_{\{j=1\}}=2j-j^2+j(j-2)_+ .
$$
Thus the second input gives
$$
\langle\mathbf1_{\{X_0=1\}}\rangle_t\ge
(1-M)\langle X_0\rangle_t+\langle X_0(X_0-2)_+\rangle_t-o(1).
$$
Let $P$ denote the simple random walk transition matrix. The sleeper indicator $S_0=\eta_0-X_0$ gains at rate $\lambda\mathbf1_{\{X_0=1\}}$ and loses at rate $S_0(PX)_0$. The difference of their time averages is $O(1/t)$. By symmetry and translation invariance $\langle S_0(PX)_0\rangle_t=\langle X_0(PS)_0\rangle_t$. For any $0\le h\le1$ and integer $j\ge0$,
$$
jh-\lambda j(j-2)_+\le K_\lambda h .
$$
Indeed one can multiply the subtracted term by $h$ to get an upper bound and apply the definition for $j\ge2$. Use $h=(PS)_0$ and $j=X_0$. Combining the estimates yields
$$
\lambda(1-M)\langle X_0\rangle_t
\le K_\lambda(M-\langle X_0\rangle_t)+o(1).
$$
This gives (1). For $M\ge1$ use conservation of the mean.

For comparison, dropping the nonnegative remainder in the identity and applying Cauchy–Schwarz to $\langle S_0(PX)_0\rangle_t$ gives only the denominator $1+\lambda^2(1-M)^2/(1+M)$ when $M<1$. At $M=\rho<1$ the new denominator is strictly larger. Indeed $\rho\ge\lambda/(1+\lambda)$ by [Rolla, Theorem 7.1](https://arxiv.org/pdf/1906.05037#page=35). If $\lambda\ge1/3$ then $\lambda(1-\rho)K_\lambda\le2\rho<1+\rho$. For smaller $\lambda$ use $\lambda K_\lambda\le(1+2\lambda)^2/4<1$ from the real quadratic maximum.

## 2. The tilted input and the test function

Take a nonzero nonnegative continuous compactly supported weight $w$ on $\mathbb R^d$. Assume that for $w_L(x)=w(x/L)$ on the lattice with integer $L$,

$$
\limsup_{L\to\infty}L^{2-d}\sum_x\bigl[(I-P)w_L(x)\bigr]_+\le D
\tag{2}
$$

for some finite positive $D$. Take a continuous profile $f$ with $\zeta\le f\le M$, equal to $\zeta$ outside a fixed compact set. Define

$$
W=\int w,\qquad
G=\int w(f-\rho)>0,\qquad
H=\int \left(f\log(f/\zeta)-f+\zeta\right).
$$

All integrals are over $\mathbb R^d$ with Lebesgue measure. Our bound is

$$
R_d(\zeta)\le H\left(\frac{D\,A(M)}G\right)^{d/2}.
\tag{3}
$$

In particular $A(M)$ may be replaced by $B(M)$. The profile and test function are fixed while sending time to infinity.

Start instead under $\widetilde{\Pr}_L$ from independent Poisson counts of means $f(x/L)$, all active. For every site and every $t$,

$$
\int_0^t\widetilde{\mathbb E}_L X_x(s)\,ds
\le\int_0^t\mathbb E_M X_0(s)\,ds .
\tag{4}
$$

Indeed thin the homogeneous initial counts to the desired profile and couple with common instruction stacks and common site clocks at each rank as in [PC-11498, physical-time coupling §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/current/current.md#2-coupling-the-physical-clocks). No embedding or translation invariance of the lower law is needed with initially ordered counts. At equality of local instruction counts the lower total is at most the upper total because arrivals are ordered. An upper sleeper at such equality implies a common last sleep symbol and at most one particle below, preventing an unmatched lower update. Hence cumulative departures are ordered in finite killed boxes. Passing the coupling in law to the lattice uses the same marginal local convergence proof since both first moments are uniformly bounded in space. Taking expectations of the jump counters gives (4). Instantaneous active counts need no monotonicity.

For $Z_t=\sum_x w_L(x)\eta_x(t)$, summing the jump compensators gives

$$
\widetilde{\mathbb E}_L Z_t
=\sum_x w_L(x)f(x/L)
-\sum_x (I-P)w_L(x)\int_0^t\widetilde{\mathbb E}_L X_x(s)\,ds .
$$

Choose $L=\lceil a\sqrt t\rceil$ with $a^2>D A(M)/G$. By (2), (4) and Riemann sums,

$$
\liminf_{t\to\infty} L^{-d}\widetilde{\mathbb E}_L Z_t
\ge \rho W+G-\frac{D A(M)}{a^2}>\rho W .
\tag{5}
$$

## 3. From retained mass to activity

Choose a fixed macroscopic cube containing the supports of $w$ and $f-\zeta$ in its interior, and let $V_L$ be its dilate by $L$ intersected with the lattice. Under the tilted law,

$$
\widetilde{\mathbb E}_L Z_t^2\le C_a L^{2d}.
\tag{6}
$$

To see this, give each initial particle an independent rate-one walk run on its accumulated active time. The number of initial labels whose unrestricted walks could enter $V_L$ through time $t$ is Poisson by thinning. Its mean is at most $M\mathbb E[(C L+2R_t)^d]$ where $R_t$ is one walk's maximum displacement by time $t$ in maximum norm. Indeed sum over the possible starting sites of a path translated to visit the cube. The mean is $O_a(L^d)$ by the martingale maximal inequality since $d\le2$. This count times $\|w\|_\infty$ bounds $Z_t$ and proves (6).

Equations (5) and (6) imply that $Z_t>(\rho W+\varepsilon)L^d$ with probability bounded below for some $\varepsilon>0$, by Cauchy–Schwarz. We show that the part of this event on which $V_L$ is entirely inactive has probability tending to zero.

Take a fixed fine cubical partition of the macroscopic cube. In each cell use a lattice cube of side $l$ equal to the integer part of the scaled cell side, leaving $O(L^{d-1})$ sites in gaps for this fixed partition. If the region is inactive, each site has count at most one. By uniform continuity of $w$ and upper Riemann sums, for a sufficiently fine partition and some $b>\rho$ close enough to $\rho$, the high weighted mass therefore requires at least one of the lattice cubes to contain more than $b l^d$ sleepers.

Fix such a cube $Q$. The expected number of arrivals from outside $Q$ by $t$ is at most $C_d l^{d-1}Mt$ by (4). With probability tending to one the count is at most $K=L^{d+4}$. There are at most $(K+1)^{C_d l^{d-1}}=\exp(o(l^d))$ possible vectors of imports supported on the inner boundary of $Q$. At any fixed vector and fixed initial counts in $Q$, advance all imports to the start, then stabilize with jumps out of $Q$ killed. Use the same interior instruction stacks. If this vector was the realized one and $Q$ is inactive at time $t$, this stabilization has exactly the observed final configuration on $Q$. This is the stack abelian property with arrivals advanced to the start, as in [Rolla §2](https://arxiv.org/pdf/1906.05037). No sleeper was present initially. The upper tail of §1 at each fixed vector, summed over these vectors, tends to zero. This argument never conditions the stacks on their realized imports. There are only finitely many cells. We have proved

$$
\widetilde{\Pr}_L(\text{some site of }V_L\text{ is active at }t)\ge c>0
\tag{7}
$$

for all large $t$.

## 4. Cost under the original Poisson law

Only the initial distribution changed. The log likelihood ratio of the tilted law relative to the original law is

$$
Y_L=\sum_x\left[\eta_x(0)\log\frac{f(x/L)}{\zeta}-f(x/L)+\zeta\right].
$$

Its mean under the tilted law is $L^d(H+o(1))$ by a Riemann sum. Its variance is $O(L^d)$ by independence and the fixed bounds on $f$. Thus for any $\varepsilon'>0$ the event in (7) together with $Y_L\le(H+\varepsilon')L^d$ has tilted probability at least $c/2$ for large $t$. Changing measure and using translation invariance only under the original law gives

$$
|V_L|\Pr_\zeta(X_0(t)>0)
\ge(c/2)e^{-(H+\varepsilon')L^d}.
$$

Now let $t\to\infty$, then $\varepsilon'\downarrow0$, then $a^2\downarrow D A(M)/G$. This proves (3). All constants used before the time limit may depend on the fixed density and on the profiles.
