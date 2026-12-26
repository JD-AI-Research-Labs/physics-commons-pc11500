# Survival under the modified planar kernel

Use the confined process and notation of [the planar result](plane.md). Keep $b>1$ fixed and take $n^{14}\le t<(n+1)^{14}$. We first let $k/N\to m$, where $\rho<m<1$. For any deterministic all-active placement of these particles we claim

$$
\Pr_Q(\text{extinction by }t)\longrightarrow0
\tag{31}
$$

uniformly over the placements. This allows a diagonal choice with $k/N\to\rho$.

## 1. Killed networks and the inputs used

Fix a small $\delta>0$ and let $D$ consist of lattice sites with $i/(n+1)\in[\delta,1-\delta]^2$. Use the kernel $Q$ with jumps out of $D$ killed. Killing is accessible from every vertex, also after further restriction to subboxes. We use the following results from [PC-11498](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/tree/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3). The network comparison and cube arguments there credit Shmalo and [Titov, PC-7383](https://github.com/OpenRSI-Foundation/physics-commons/issues/7501).

1. On a killed network $B$, write $\nu_B$ for the final law of ordinary stabilization from one active per site. For arbitrary deterministic all-active input, the upper tail of the total retained is bounded by the corresponding tail under $\nu_B$. This follows from the [signed-input lemma](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/all-dimensions.md#signed-input-on-a-killed-graph), since the ordinary legal stabilization gives a certificate.
2. For a partition of $D$ into blocks $B$, the probability of any event on their final configurations under $\nu_D$ is at most that under $\bigotimes_B\nu_B$ multiplied by
$$
\frac{\prod_B\Delta_B(Q)}{\Delta_D(Q)},\qquad
\Delta_B(Q)=\det(I-Q_{BB}).
$$
This is [the block comparison, equation (11)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/wired.md#2-a-determinant-bound-on-blocks), using the initial state with two per site to ensure coverage. It applies to the present nonuniform kernel. The determinants are probabilities of having no directed cycle in a choice of one independent arrow per site, killing outgoing arrows.
3. For the ordinary symmetric kernel $P$ killed on exiting a side-$l$ square, the final total under the law from one active per site exceeds $(\rho+\epsilon)l^2$ with probability at most $\exp(-c_\epsilon l^2)$ for every $\epsilon>0$ and large $l$. This is [the exponential cube bound](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/wired.md#4-exponential-upper-tail-in-a-cube). Also for such squares the logarithm of $\Delta_B(P)$ divided by area tends to a finite constant as the side grows, by [the trace expansion, §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/wired.md#3-mean-of-a-wired-cube).

## 2. Passing the upper tail to the modified kernel

For a fixed large $l$, partition $D$ into $J$ full squares of side $l$ and $O(ln)$ remaining singletons. Since the relative difference between each directional probability in $D$ and $1/4$ is $O_{\delta,b}(1/n)$, each determinant in the second input differs from its value for the ordinary walk by a factor bounded above and below by $\exp(\pm C_{\delta,b}|B|/n)$, using $B=D$ for the denominator. This follows by comparing the products of probabilities of the arrow choices before summing the acyclic ones. Consequently

$$
\lim_{l\to\infty}\limsup_{n\to\infty}
\frac1{|D|}\left|\log\frac{\prod_B\Delta_B(Q)}{\Delta_D(Q)}\right|=0 .
$$

Indeed the two limits for the ordinary determinants cancel by the third input and singletons have determinant one.

Take $0<\epsilon<1$. On each full block the law $\nu_B$ converges, uniformly in its location as $n\to\infty$ at fixed $l$, to that for the ordinary killed walk. The finite state space has a path to stabilization from every state by routing active particles to the sink. For kernels close to the ordinary one the probability of finishing in a fixed number of steps is thus uniformly bounded below for fixed $l$. This gives the asserted continuity by truncating the paths. The third input shows that for all large $l$, then sufficiently large $n$ depending on $l$, the probability of more than $(\rho+\epsilon/2)l^2$ retained in a full block is bounded by $\exp(-c l^2)$ for some $c>0$ independent of $l$.

If the final total exceeds $(\rho+\epsilon)|D|$, at least $\epsilon J/4$ full blocks must exceed their threshold for large $n$, since final occupancy is at most one per site. Under the product in the second input this costs at most $2^J\exp(-c l^2\epsilon J/4)$. Choose $l$ large enough to absorb both the combinatorial and determinant factors, then send $n$ to infinity. By the first and second inputs, uniformly over deterministic all-active inputs on $D$,

$$
\Pr_Q(\text{retained total in killed }D>(\rho+\epsilon)|D|)
\le e^{-c' |D|}
\tag{32}
$$

for some $c'>0$ and large $n$.

## 3. Counting imports

Choose $\delta,\epsilon>0$ small enough that $k-|U\setminus D|>(\rho+\epsilon)|D|$. The total expected number of jumps through $t$ is at most $kt=O(n^{16})$, so with probability tending to one at most $n^{18}$ occur. At extinction, move every arrival from outside $D$ to the start in the stack representation on $D$, killing every outgoing jump. For the actual vector of imports the legal stabilization recovers the final configuration on $D$. This is local commutation of arrivals and legal instructions as in [Rolla §2](https://arxiv.org/pdf/1906.05037), which does not require spatially identical jump laws. We started with no sleepers.

There are at most $(n^{18}+1)^{O(n)}$ possible vectors of imports at the inner boundary. For each fixed vector, (32) applies to the initial counts augmented by these imports. Sum over the vectors without conditioning the stacks on the realized imports. Extinction would leave more than $(\rho+\epsilon)|D|$ particles in $D$, and the count of vectors is $\exp(o(|D|))$. This proves (31).

Finally let $m_j\downarrow\rho$ with $\rho<m_j<1$ and choose increasing thresholds $n_j$ so that for all $n\ge n_j$ the choice $k=\lfloor m_jN\rfloor$ gives failure at most $1/j$ uniformly for the indicated time range, and $k/N>\rho$. Use the largest $j$ with $n_j\le n$. This gives the claimed sequence.
