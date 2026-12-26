# A bound from confinement on the diffusive time scale

Take the model and the rates on the line from [PC-11500](../weighted.md). Let $\rho$ be the critical density and $A_*$ the supremum of the mean activity at zero over translation-invariant stationary laws of almost sure density $\rho$ and finite second moment. Put

$$
I(\zeta)=\rho\log(\rho/\zeta)-\rho+\zeta .
$$

For every fixed $0<\zeta<\rho$ we prove

$$
R_1(\zeta)=\limsup_{t\to\infty}
\frac{-\log\Pr_\zeta(X_0(t)>0)}{\sqrt t}
\le 2\sqrt{2 A_* I(\zeta)}.
\tag{16}
$$

This also bounds the rate for $\Pr_\zeta(T_0>t)$. By [the stationary sleeper balance](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/current.md#4-explicit-loss-to-sleep),

$$
A_*\le\frac{\rho K_\lambda}{K_\lambda+\lambda(1-\rho)},
\qquad K_\lambda=\max_{j=2,3,\ldots}j(1-\lambda(j-2)).
$$

In particular the upper bound in (16) grows at most as $\sqrt{\log(1/\zeta)}$ at small density. If $A_*=0$ it forces vanishing of the rate at **every** fixed subcritical density.

## 1. Isolation at fixed cost

There is a constant $b>0$ depending on $\zeta,\lambda$ such that a half-line with independent Poisson active counts of mean $\zeta$ has probability at least $b$ of never sending a particle out across its endpoint. This assertion refers to the process killed at that exit.

Here is one proof using [the cut estimate](cuts.md). With positive probability, a fixed edge is a cut in the full-line stabilization. Keeping the same instruction stacks, removing the initial particles on one side and killing any jumps across the edge can only decrease the number of such jumps. This follows by domain monotonicity in finite intervals and passage to the limit. The resulting zero-exit probability applies to the actual time evolution too, by approximation on bounded time intervals as in the final section of the cited estimate. This proves the assertion. Left and right half-lines can be sampled independently of one another and of any prescribed finite middle interval. The event that neither side sends particles in has probability at least $b^2$. If the middle process also sends no particles out, these three processes agree with the full dynamics up to the time under consideration. This follows by coupling until the first crossing of either dividing edge.

## 2. A tilted interval

Fix any $D>0$. For each $t$ let $n=2H-1$ be an odd integer with $t/n^2\to D$ and take $[1,n]$ as the middle interval. Under the original Poisson law require a total of $k$ initial particles there, where $k/n=m\to\rho$. Conditional on this total their positions are independent uniforms on the interval. The probability of that total is

$$
\exp[-n I(\zeta)+o(n)]
\tag{17}
$$

by Stirling's formula. We will choose $k$ just above criticality.

Run the dynamics from this conditional initial law with the confined jump kernel of [PC-11501 §1](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/upper.md#1-a-confined-walk),

$$
h_i=\min(i,2H-i),\quad g_i=(h_{i-1}+h_{i+1})/2,\quad
Q_{ij}=\frac{h_j}{2g_i}\quad (|j-i|=1).
$$

The conventions are $h_0=h_{2H}=0$ and zero transition probability to other sites. The time rates of jumps and sleep are unchanged. Under this confined law let $E$ be survival at $t$.

We may ensure $\Pr_Q(E)=1-o(1)$. Indeed for fixed limiting density $m_0\in(\rho,1)$, the [central-interval bound and import argument of PC-11501 §§2–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/upper.md#2-a-central-interval-with-killing) give survival to $n^9$ with probability tending to one uniformly in the initial active counts totaling $\lfloor m_0 n\rfloor$. Specifically, an inactive system would leave more than $(\rho+\epsilon)$ particles per site on average in an interval excluding sufficiently small end fractions. Advance the arrivals at the two new endpoints to the beginning. At each fixed pair of import counts the cited estimate is exponential and uniform over all deterministic active inputs there, including the original restrictions. There are only polynomially many pairs on the event of at most $n^{12}$ jumps, which has probability tending to one. Thus the proof for a pile works unchanged for this input. Choose fixed $m_j\downarrow\rho$ and switch to $\lfloor m_j n\rfloor$ at increasing thresholds in $n$ ensuring failure at most $1/j$ and density error with respect to $m_j$ at most $1/j$. Since $t\le n^9$ eventually, this gives the desired sequence.

For a confined path, the log likelihood of the original path relative to the confined one at this same initial law is

$$
Y=\sum_i(\eta_i(0)-\eta_i(t))\log(h_i/H)
       +N_H(t)\log(1-1/H),
\tag{18}
$$

where $\eta_i$ counts all particles, and $N_H(t)$ counts jumps from the midpoint. Indeed $g_i/h_i$ is one except at the midpoint. The other factors in $(1/2)/Q_{ij}$ telescope along each particle trajectory. Unlike the pile calculation the first sum can have either sign.

## 3. Energy and current over a diffusive time interval

Write $\langle\cdot\rangle$ for confined expectation averaged over $[0,t]$, without conditioning on $E$. Use the reversible weights and edge flows

$$
Z=\sum_i h_i g_i,\qquad
\pi_i=h_i g_i/Z,\qquad c_i=h_i h_{i+1}/(2Z)\quad(1\le i<n).
$$

Put $a_i=\langle X_i\rangle$ and $f_i=a_i/\pi_i$. Counting crossings gives

$$
c_i(f_i-f_{i+1})=\frac1t\left(mi-\mathbb E_Q\sum_{j\le i}\eta_j(t)\right).
\tag{19}
$$

In particular the right side is between $-m(n-i)/t$ and $mi/t$. This one-sided control near each end is useful at diffusive times.

Let $d_i=\min(i,n+1-i)$. For all sufficiently large $n$,

$$
0\le f_i/n\le C_D(1+\log(n/d_i)).
\tag{20}
$$

In the middle third at least one $a_i$ is bounded by an absolute constant because $\sum_i a_i\le k$. There $\pi_i$ is of order $1/n$, and (19) bounds the successive differences of $f_i$ by $C_D$ throughout that third. This also holds with a constant depending on the compact subinterval when restricted to any compact subinterval of $(0,1)$ in the coordinate $u_i=i/(n+1)$. From the middle towards the left, (19) bounds $f_i-f_{i+1}$ above by $C_D n/i$, using $c_i=i(i+1)/(2Z)$ for $i<H$ and $Z\asymp n^3$. Towards the right use the other side of (19). Summing proves (20).

The next step uses a change from the energy for the long observation period in [PC-11501](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/current.md#1-a-weighted-moment-identity). **Centre the cumulative mass at the uniform density** $m=k/n$, putting

$$
B_i(s)=\sum_{j\le i}(\eta_j(s)-m),\qquad
V(s)=\tfrac12\sum_{i<n} B_i(s)^2/c_i .
$$

The initial binomial counts give $\mathbb E_Q B_i(0)^2=k(i/n)(1-i/n)$, so $\mathbb E_Q V(0)=O(n^3\log n)$. The generator summed over edges gives exactly

$$
\frac{\mathbb E_Q V(t)}{t n^2}
+\frac1n\sum_i\frac{\langle X_i^2\rangle}{n\pi_i}
+\frac{f_1+f_n}{2n^2}
=\frac{\mathbb E_Q V(0)}{t n^2}
+(1+m)\frac1n\sum_i\frac{f_i}n .
\tag{21}
$$

Indeed $B_i$ changes by $-1$ or $+1$ across its own edge only. The linear part of the drift summed over edges is $-\sum_i(\eta_i-m)X_i/\pi_i$, using $B_0=B_n=0$. Since $\eta_i X_i=X_i^2$, and the quadratic part is $\sum_i X_i/\pi_i$ less half the two endpoint terms, averaging yields (21).

## 4. Equality in the limit

Along a subsequence we can suppose $f_i/n$ converges locally uniformly in the interior to a continuous function $F(u)$, by (19)–(20) and linear interpolation. Then $n\pi_i\to w(u_i)$ uniformly in the sense of a vanishing maximum difference, where $w(u)=12\min(u,1-u)^2$. Thus $a_i$ tends to $w(u)F(u)$ locally uniformly. The logarithmic bound (20) gives

$$
\frac1n\sum_i f_i/n\longrightarrow\int_0^1 F(u)\,du .
$$

Indeed the two end regions of relative width $\delta$ contribute $O_D(\delta(1+|\log\delta|))$ for small $\delta$ by summing or integrating the logarithm.

The initial energy term in (21) tends to zero. The unweighted site average of $\langle X_i^2\rangle$ is bounded since $\max n\pi_i$ is bounded. Look at a uniformly chosen site and independent uniform observation time in $[0,t]$, keeping the macroscopic location and the entire configuration viewed from the site. Passing to a further subsequence gives a limit $du\,\nu_u$. For almost every $u$, $\nu_u$ is translation invariant and stationary for the original infinite-line dynamics with

$$
\mathbb E_{\nu_u} X_0=w(u)F(u).
$$

These claims use [the local-limit argument of PC-11501 §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/current.md#2-stationarity-in-a-local-limit). The inputs there are the averaged second-moment bound just obtained, convergence of $Q$ to symmetric jumps locally in the interior and a diverging observation interval, all valid here. In particular shifting time by fixed $s$ costs at most $2s/t$ in bounded tests. Random centring bounds the initial expected count at every offset by $k/n$ and controls mismatched jump directions in the common-clock coupling. Uniform integrability and testing against continuous functions supported away from the endpoints identify the displayed first moment.

Fatou's lemma and the stationary inequality in [PC-11501 §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/current.md#3-no-contribution-from-active-densities-above-the-threshold) give

$$
\liminf\frac1n\sum_i\frac{\langle X_i^2\rangle}{n\pi_i}
\ \ge\ \int_0^1\frac{\mathbb E_{\nu_u} X_0^2}{w(u)}\,du
\ \ge\ (1+\rho)\int_0^1F(u)\,du .
$$

The middle integral is finite by (21). The last inequality uses zero activity at deterministic densities below $\rho$ and the stationary identity for the active second moment conditional on the spatial density. By (21) the same last expression bounds the limsup from above. Equality implies $w(u)F(u)\le A_*$ almost everywhere since any activity must be carried by the component at density $\rho$. Continuity gives the same bound at the centre. Also the first term on the left of (21) must tend to zero. As every subsequence admits this argument,

$$
\limsup a_H\le A_*,
\qquad
\mathbb E_Q V(t)=o(n^4).
\tag{22}
$$

## 5. Endpoint cancellation and the cost

Let $\ell_i=\log(h_i/H)$. Summation by parts gives

$$
\left|\sum_i(\eta_i(s)-m)\ell_i\right|
=\left|\sum_{i<n} B_i(s)(\ell_i-\ell_{i+1})\right|
\le \sqrt{2V(s)}\left(\sum_{i<n} c_i(\ell_i-\ell_{i+1})^2\right)^{1/2}.
$$

The sum in parentheses is $O(n^{-2})$ since on the left half the differences have absolute value $\log(1+1/i)\le1/i$ and $c_i=i(i+1)/(2Z)$, with the reflected bound on the right. Thus the first sum in (18) has expected absolute value $o(n)$ by (22) and the initial energy bound. This controls the log likelihood despite its singular weights at the ends.

By conditional Jensen the probability, given the total in (17), of survival with no exits is at least $\Pr_Q(E)\exp(\mathbb E_Q[Y\mid E])$. The first sum still costs only $o(n)$ conditionally because $\Pr_Q(E)\to1$. Use $\mathbb E_Q N_H(t)=t a_H$ to bound the second term from below by $t a_H\log(1-1/H)/\Pr_Q(E)$. Using (22), (17), and the independent half-lines of §1, the full-line probability of some activity in $[1,n]$ at time $t$ is at least

$$
\exp[-n(I(\zeta)+2D A_*+o(1))] .
$$

By translation invariance this probability is at most $n\Pr_\zeta(X_0(t)>0)$. Dividing the logarithmic cost by $\sqrt t$ gives the bound $(I(\zeta)+2D A_*)/\sqrt D$ for every $D>0$. Minimizing over $D$, including $D\to\infty$ when $A_*=0$, proves (16).
