# No positive exponential rate in the plane

Consider symmetric nearest-neighbour activated random walk on $\mathbb Z^2$ with rate-one jumps, sleep rate $\lambda>0$ when alone and immediate reactivation by arrivals. Start from independent Poisson active counts of any fixed mean $\zeta>0$. Write $\eta_x$ for the total, $X_x$ for the active count and $T_0$ for the last time of activity at zero.

**Theorem.** For every $\lambda>0$ and $\zeta>0$,

$$
\lim_{t\to\infty}\frac{-\log\Pr_\zeta(X_0(t)>0)}{t}
=\lim_{t\to\infty}\frac{-\log\Pr_\zeta(T_0>t)}{t}
=0 .
\tag{26}
$$

In particular the purely exponential prediction at small density fails in dimension two. The argument does not determine the sharp time scale. It allows decay faster than every stretched exponential with power strictly below one.

## 1. Choice of a confined process

Use the square $U=\{1,\ldots,n\}^2$, volume $N=n^2$ and $n=\lfloor t^{1/14}\rfloor$. On the unit square put

$$
r(u)=2\left\|u-(1/2,1/2)\right\|_\infty,\qquad
h(u)=\min\left(1,\frac{\log(1/r(u))}{b}\right)
$$

with $h=1$ at the centre, where $b>1$ is fixed until after the time limit. This profile equals one on a square of positive area, is positive in the interior, zero at the boundary, and Lipschitz for each fixed $b$. Write $h_i=h(i/(n+1))$ on $U$ and extend by zero on the exterior lattice. For the simple walk matrix $P$ put

$$
g_i=(Ph)_i,\quad
Q_{ij}=\frac{P_{ij} h_j}{g_i},\quad
Z=\sum_{i\in U}h_i g_i,\quad
\pi_i=h_i g_i/Z\quad (i\in U).
$$

All $g_i$ on $U$ are positive for large $n$. Modify only the jump kernel to $Q$, keeping each active particle's total jump rate equal to one. The process cannot leave $U$. Its one-walker jump matrix is reversible with $\pi_i Q_{ij}=h_i h_j/(4Z)$ on each internal edge. In every fixed compact subset of the open square, the four jump probabilities differ from $1/4$ by $O_b(1/n)$ with the constant also depending on the compact subset.

Let $\rho=\zeta_c(2,\lambda)$ be the critical density for the ordinary model. We use $0<\rho<1$, see [Rolla §1.5](https://arxiv.org/pdf/1906.05037) and [Asselah, Forien and Gaudillière, Theorem 1.1](https://arxiv.org/pdf/2210.04779#page=3). Initially use a deterministic number $k$ of active particles in $U$, with $k/N\to\rho$. We need two results, proved separately.

* [Survival](survival.md). One may choose $k$ approaching this density from above such that the probability under $Q$ of survival at time $t$ tends to one, uniformly in the initial active placements.
* [Mean activity](current.md). For any such sequence with $k/N\to\rho$, put $a_i=t^{-1}\int_0^t\mathbb E_Q X_i(s)\,ds$ and $A=\sum_i a_i$. Then
$$
\max_{i\in U}|a_i/\pi_i-A|=o(1),\qquad \limsup A/Z\le\rho .
\tag{27}
$$

The second estimate is important. The trivial bound $A\le k$ allows $A/Z$ to grow with $b$.

## 2. Path cost

For paths from the same deterministic initial state, the confined law through time $t$ is absolutely continuous with respect to the ordinary dynamics on the full plane with the exterior initially empty. Let $\mathcal H_t$ be its relative entropy. The path likelihood ratio is the product over actual jumps of $Q_{ij}/P_{ij}$. Total rates and all sleep rules agree in the states visited. Hence

$$
\frac{\mathcal H_t}{t}
=\sum_i a_i\sum_j Q_{ij}\log(Q_{ij}/P_{ij})
=A\sum_i\pi_i\log(h_i/g_i)+o(1).
$$

The error follows from (27) since the relative entropy of a row is at most $\log4$. Only transitions of positive $Q$ probability contribute. For the second equality use $\log(Q_{ij}/P_{ij})=\log h_j-\log g_i$ and invariance of $\pi$. The elementary inequality $\log x\le x-1$ now gives

$$
\frac{\mathcal H_t}{t}
\le \frac{A}{Z}\mathcal E_n(h)+o(1),
\qquad
\mathcal E_n(h)=\sum_i h_i(h_i-g_i)
=\frac14\sum_{\{i,j\}:i\sim j}(h_i-h_j)^2 .
\tag{28}
$$

The edge sum includes edges to the exterior once each. Riemann sums of forward differences in the two coordinate directions yield

$$
\lim_{n\to\infty}\mathcal E_n(h)
=\tfrac14\int_{[0,1]^2}|\nabla h|^2\,du
=\frac{2}{b}.
\tag{29}
$$

Indeed $h$ is smooth off finitely many line segments with bounded gradient for fixed $b$. The area inside level $r$ of the square radius is $r^2$, and $|\nabla r|=2$ almost everywhere. The integral is therefore $\int_{e^{-b}}^1 4(2r)\,dr/(b^2r^2)=8/b$. Keeping $b$ fixed is essential to this passage.

Let $E$ be survival at $t$ without any jump outside $U$ by then. Write $q$ and $p$ for its probabilities from the prescribed starting state under the confined and ordinary laws. The survival result gives $q\to1$. Relative entropy on the binary observation $\mathbf1_E$ is at most $\mathcal H_t$, by Jensen applied on $E$ and its complement. Thus

$$
q\log(1/p)\le \mathcal H_t+\log 2,\qquad
\limsup_{t\to\infty}-t^{-1}\log p\le 2\rho/b .
\tag{30}
$$

## 3. Isolating the square from outside arrivals

Require exactly one particle at each of a prescribed set of $k$ sites of $U$ and zero at its remaining sites. Under the original Poisson law this has probability $\zeta^k e^{-\zeta N}=\exp[-o(t)]$. We show that forbidding exterior particles from entering $U$ also costs only $\exp[-o(t)]$.

Assign to each exterior particle a rate-one independent free walk, run on the particle's accumulated active time. It suffices that none of the free walks visit $U$ through time $t$. By Poisson thinning the probability of this event is

$$
\exp\left[-\zeta\sum_{x\notin U}\Pr_x(\tau_U\le t)\right],
$$

where $\tau_U$ is the hitting time by a free walk. This uses only exterior randomness. The sum is $O(t/\log(t/n^2))$.

To prove the bound, let $Y$ be a planar rate-one simple walk. For $s\ge C n^2$ and $x,y\in U$,

$$
\Pr_x(Y_s=y)\ge c/s.
$$

Indeed the two coordinates are independent rate-$1/2$ walks. In each coordinate the displacement is the difference of two independent Poisson variables of mean $s/4$. For displacement $j$ with $|j|\le n$, sum over values of the first variable within $\sqrt s/2$ of its mean. For large $s$ each corresponding pair of probabilities is bounded below by $c/s$ by Stirling's formula, since both values are within $2\sqrt s$ of that mean. This gives $c/\sqrt s$ in one coordinate and proves the planar estimate.

Starting at any site in $U$, the expected time spent in $U$ during the next $t$ units is therefore at least $c N\log(t/n^2)$ for large $t$. On the other hand, summing over **all** starting sites gives total expected occupation through $2t$ equal to $2tN$, by symmetry and conservation of transition probabilities. Apply the strong Markov property on first entering by $t$ to prove the asserted sum bound. Since $t/n^2\to\infty$, the exterior event has the required cost.

Run the interior system independently up to its first exit. When it stays inside and the exterior event holds, the two evolutions have no interaction up to $t$. One can first do this in finite killed boxes, where the independent label construction is immediate. The exterior lower bound is uniform in the box because it already forbids visits by all free walks on the lattice. Pass to the infinite model for each fixed $t$ by [finite-time continuity, PC-11498 §1](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/invariant.md#1-local-continuity-in-finite-time).

## 4. Return to the Poisson law

By independence and (30), the probability of some activity in $U$ at $t$ has upper logarithmic cost per unit time at most $2\rho/b$ in the limit. By translation invariance of the original law, this probability is at most $N\Pr_\zeta(X_0(t)>0)$. Since $\log N=o(t)$ and $b$ is arbitrarily large, this proves (26) for time-$t$ activity. Right continuity gives the same conclusion for $T_0>t$.
