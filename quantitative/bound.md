# An explicit subexponential lower bound in the plane

For the symmetric planar model and notation of [the planar result](../plane/plane.md), for each fixed $\zeta,\lambda>0$ we prove

$$
\Pr_\zeta(T_0>t)\ \ge\ \Pr_\zeta(X_0(t)>0)
\ \ge\ \exp[-C t/\log\log t]
\tag{35}
$$

for all sufficiently large $t$. We use an additional quantitative input on the final mass of killed squares. The proof of the qualitative zero rate in [the planar result](../plane/plane.md) is independent of that input.

## 1. Parameters and the square estimate

Take $n=\lfloor t^{1/40}\rfloor$, $N=n^2$, $U=\{1,\ldots,n\}^2$ and set

$$
d_n=(\log n)^{-1/16},\qquad
b=(\log\log n)/64,\qquad
l=\lfloor n^{1/20}\rfloor .
$$

Use the logarithmic profile $h$ with this $b$, and $g,Q,\pi,Z$ as in [the planar proof §1](../plane/plane.md#1-choice-of-a-confined-process). Start $k=\lceil(\rho+20d_n)N\rceil$ active particles in $U$, where $\rho=\zeta_c(2,\lambda)$. Since $\rho<1$, for large $n$ we can put them at distinct sites. We use $t\in[n^{40},(n+1)^{40})$ throughout.

In the interior where each coordinate of $i/(n+1)$ lies in $[d_n,1-d_n]$, fit disjoint complete $l$ by $l$ lattice squares starting from the lower left. At most $6d_n N$ sites remain uncovered, including the margin. Denote the collection by $\mathcal B$.

For an isolated $B\in\mathcal B$ kill jumps out. Write $S_B$ for the final count from one active particle per site. The quantitative input is the stationary part of [Titov, PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), [pinned proof §§1–4](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md). For the ordinary symmetric kernel $P$ in dimension two it gives, taking $a=1/2$ there,

$$
\Pr_P\bigl(|S_B/l^2-\rho|>C(\log l)^{-1/12}\bigr)
\le \exp(-l^{3/2}).
\tag{36}
$$

We only need the finite square statement of this proposed result, with its credited inputs from Shmalo. We detail below how to transfer it to $Q$ and to configurations observed during evolution.

Throughout the interior the ratio of each directional probability in $Q$ to that in $P$ is $1+O((\log n)^2/n)$. Indeed $h_i\ge c d_n/b$ there and adjacent values change by at most $C e^b/(bn)$. This comparison includes directions out of $B$. The cost ratio for any prescribed path of at most $l^6$ jumps in $B$ is between $1/2$ and $2$ for all large $n$, since $l^6(\log n)^2/n\to0$. This applies to joint trajectories, with identical sleep rates and the exit direction recorded at kills.

From any site an ordinary walk exits $B$ within $C l^2$ jumps with probability at least $1/2$, by projecting to one coordinate, using the mean exit time on a one-dimensional interval and applying Markov's inequality. By path comparison the corresponding probability under $Q$ is at least $1/4$. Thus each free label has probability at most $e^{-c l^2}$ of requiring more than $l^4$ jumps to exit, by restarting. Allowing sleeps can only reduce the number of jumps made by that label before stabilization, in the representation by free paths on active time. Therefore the probability of more than $l^6$ jumps from $l^2$ initial labels is at most $l^2 e^{-c l^2}$ under $Q$. Since $(\log l)^{-1/12}=o(d_n)$, (36) gives uniformly

$$
\Pr_Q(|S_B/l^2-\rho|>d_n)\le 3e^{-l^{3/2}}
\tag{37}
$$

for large $n$.

## 2. A simultaneous test for all observed inputs

Use the instruction stacks for $Q$ with sleep attempts of probability $\lambda/(1+\lambda)$. For a deterministic vector of imports supported at the inner boundary of $B$, add these particles to the initial active counts there and stabilize in $B$ killing all outgoing jumps.

The probability of a final count above $(\rho+d_n)l^2$ is at most the right side of (37) for every fixed vector. This follows by the [signed-input comparison](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/all-dimensions.md#signed-input-on-a-killed-graph), using the ordinary legal stabilization as the certificate. For vectors with total at least $n^{20}$, we also have a lower bound. We give the coverage detail since it is essential for this direction.

From any site, the probability for a $Q$ walk to visit any specified $y\in B$ before exit is at least $c l^{-6}$. For the ordinary rate-one walk killed at exit, the two coordinate kernels are independent one-dimensional killed rate-$1/2$ kernels. At time $s=C(l+1)^2$, each has entry from $x$ to $z$ equal to

$$
\frac{2}{l+1}\sum_{j=1}^l
\sin(j\theta x)\sin(j\theta z)
\exp[-s(1-\cos(j\theta))/2],
\qquad \theta=\pi/(l+1),
$$

by the finite sine diagonalization. The first term is at least $c_C l^{-3}$. The absolute sum of the others relative to it is at most $\sum_{j\ge2}j^2 e^{-cC(j^2-1)}<1/2$ for large fixed $C$, since $|\sin(jv)|\le j|\sin v|$ and $\cos\theta-\cos(j\theta)\ge c(j^2-1)/(l+1)^2$. The product gives the desired ordinary bound. Discard paths making more than $l^3$ jumps by that time, costing at most $e^{-c l^3}$ by a Poisson tail. Compare the remaining paths to $Q$ as in §1.

Route excess particles while keeping one active at each visited site. Initially set aside one at each occupied site. Process the remaining labels in a fixed order, stopping each at the first vacant site or upon exit. These moves are legal since every departing label has company. The jump arrows in this routing can be sampled as independent paths killed on exit, stopped at the first vacancy. At least $n^{20}-l^2$ labels are processed. For a fixed $y$ the number of their full paths reaching $y$ dominates a binomial variable with this many trials and probability $c l^{-6}$. If $y$ remained vacant, each such path must have been stopped early at a vacancy, and at most $l^2$ such stops occur. The Chernoff bound and a union over sites show that all sites fill except with probability at most $e^{-n^{10}}$ for large $n$. After this routing the unused stacks are fresh by sequential sampling. On coverage the remaining stabilization therefore has the law in (37). This proves the claimed lower-tail control at every fixed sufficiently large input.

There are at most $(n^{44}+1)^{4l}$ vectors per block with total at most $n^{44}$. Sum the estimates over these vectors and all full squares. Since $l\log n=o(l^{3/2})$, with failure probability at most $\exp(-c l^{3/2})$ we have simultaneously

* a final count at most $(\rho+d_n)l^2$ for every such vector,
* a final count at least $(\rho-d_n)l^2$ whenever its total is at least $n^{20}$.

This union is over deterministic choices on the original stacks. No independence of the realized imports is required.

At any observation time $s$, replay $B$ with all its imports up to $s$ placed at the start. Treat departures beyond its boundary as killed. The original internal sequence up to $s$ is legal for these data by advancing arrivals, see [Rolla §2](https://arxiv.org/pdf/1906.05037). Continuing the stabilization on the unused instructions can only decrease the total in $B$ by further exits. Consequently the **current** number of particles in every sufficiently supplied block is at least $(\rho-d_n)l^2$. If the system is extinct at $s$, the replay is already complete and the upper estimate applies.

The number of jumps by $t$ is at most $n^{44}$ except with probability $\exp(-c n^{44})$ for large $n$, by comparison with a Poisson variable of mean $kt=O(n^{42})$. On this and the simultaneous test, extinction by $t$ is impossible. Indeed at extinction there could be at most $(\rho+d_n)N+6d_n N<k$ particles. Thus survival has probability at least $1-C e^{-c l^{3/2}}$.


## 3. Large cumulative flux into every block

Let $J_i(s)$ count jumps from $i$ and $J(s)=\sum_i J_i(s)$. Up to $n^{44}$ jumps the discrepancy vector $R$ of arrivals minus their predicted counts has maximum absolute entry at most $n^{23}$ except with probability $C e^{-c n^2}$. Indeed each coordinate is a sum of bounded martingale differences over the jumps, since the sender is exposed before drawing its destination with law $Q$. Apply the maximal bounded-increment inequality and sum over sites, padding with zero increments if the process has stopped.

Set $L=\operatorname{diag}(\pi)(I-Q)$ and $G=L^+$ as in [the planar current calculation](../plane/current.md#1-flow-and-energy). We have uniformly for large $n$

$$
\pi_i\ge n^{-5},\qquad \|G\|_{2\to2}\le n^8.
$$

Indeed $Z\le N$ and $h_i\ge c/(bn)$ at every site, so every internal conductance is at least $c/(b^2 n^4)$. Each vertex has an internal neighbour. The path argument there bounds the norm by $C b^2 n^7$.

At any such observation time the vector $F_i(s)=J_i(s)/\pi_i$ satisfies

$$
L F(s)=(I-Q^\top)J_{\rm vec}(s)
=\eta(0)-\eta(s)+R(s),
$$

where $J_{\rm vec}$ denotes the column of site counts. The right side has Euclidean norm at most $2k+n^{24}$ on the discrepancy event. Apply $G$ to bound $F$ minus its unweighted mean in maximum norm. Its $\pi$-weighted mean is $J(s)$, so

$$
\max_i|F_i(s)-J(s)|\le C n^{32}.
$$

With probability at least $1-C e^{-c l^{3/2}}$, the process survives to $t$ and $J(n^{35})\ge n^{35}/2$. Indeed before extinction at least one active particle jumps at total system rate at least one. Realize jumps with one base rate-one clock used whenever active, adding the remaining rate by further clocks. On survival the base count by $n^{35}$ is bounded below as stated outside a Poisson lower tail.

Hence by $n^{35}$ each site has sent at least $n^{29}$ jumps except with the same order of failure probability. For each block fix one exterior neighbour and one adjacent site inside the block. The probability of this particular inward direction is at least $1/8$ for large $n$. The first $n^{29}$ arrows of each chosen sender contain at least $n^{20}$ such directions outside an event of probability $C e^{-c n^{29}}$, by a union bound on the unconditioned stacks. Thus the simultaneous mass lower bounds of §2 apply to **all** blocks throughout $[n^{35},t]$, except with probability $C e^{-c l^{3/2}}$.

## 4. Controlling the peak and the path entropy

Let $P_*$ be the plateau of sites with $h_i=1$. It is a square with

$$
|P_*|\asymp N e^{-2b}=N(\log n)^{-1/32}.
$$

The union of full blocks disjoint from $P_*$ has size at least $N-|P_*|-6d_n N-O(nl)$, by the area of a boundary strip. On the good event of §3 each such block has density at least $\rho-d_n$ throughout $[n^{35},t]$. Since $d_n N=o(|P_*|)$, subtracting this mass from $k$ gives

$$
\sum_{i\in P_*}\eta_i(s)\le C |P_*|
\qquad(n^{35}\le s\le t).
$$

On earlier times or exceptional realizations use $k\le2N$. With $a_i=t^{-1}\int_0^t\mathbb E_Q X_i(s)\,ds$ and $A=\sum_i a_i$, we obtain $\sum_{i\in P_*}a_i\le C |P_*|$. Here the lost time fraction is at most $n^{-5}$ and the failure probability is $O(e^{-c l^{3/2}})$.

By the mean flow calculation of [the planar current proof](../plane/current.md#1-flow-and-energy),

$$
\max_i |a_i/\pi_i-A|\le 4k\|G\|_{2\to2}/t=O(n^{-30}).
$$

On $P_*$ we have $g_i\ge1/4$ since each site has at least one neighbour in the plateau. Thus $\pi(P_*)\ge |P_*|/(4Z)$. Combining the last estimates yields $A/Z\le C$ with a constant independent of $n$.

Finally $\mathcal E_n(h)\le C/b$ uniformly for these varying profiles. Indeed adjacent heights differ by at most $C/(bn\max(r,e^{-b}))$, with $r$ the smaller of the two square radii defined in [the planar proof](../plane/plane.md). The bound includes edges to the exterior. In the region $r\le e^{-b}$ there are $O(N e^{-2b})$ incident edges. Each successive dyadic band of radii $[v,2v]$ contributes at most $C/b^2$ to the sum of squared differences since it has $O(Nv^2)$ edges. There are $O(b)$ bands. Equation (28) of the planar proof with the explicit flow error above gives

$$
\mathcal H_t/t\le C/b+O(n^{-30}).
$$

Use the binary observation of survival without exits as in (30), with confined probability tending to one. The cost of the prescribed initial placement is $O(N)$ in negative log probability, and that of forbidding visits from exterior free walks is $O(t/\log(t/n^2))=O(t/\log t)$ by [the occupation-time argument](../plane/plane.md#3-isolating-the-square-from-outside-arrivals). Translation invariance costs an additional $\log N$. These costs prove (35).

## 5. What would give a single logarithm?

Only the width of the band in (36) enters the choice of a slowly growing $b$. For example, suppose one could replace that width by $C l^{-\sigma}$ for some $\sigma>0$ with the same failure estimate. Then the argument would yield

$$
\Pr_\zeta(X_0(t)>0)\ge\exp(-C t/\log t).
$$

Indeed choose $0<\alpha<\min(1/16,\sigma/20)$, take $d_n=n^{-\alpha}$ and $b=(\alpha/4)\log n$. The interior row ratio error in §1 is now $O(n^{-1+5\alpha/4})$, still negligible over $l^6$ jumps. The plateau fraction is of order $n^{-\alpha/2}$, dominating the discarded area and the density error. The conductance and jump estimates still hold because $b=O(\log n)$. The rest of the proof gives the displayed cost. This statement is conditional. The polynomial-width concentration estimate is not assumed in (35).
