# Why the mean activity is bounded at the peak of the profile

Use the notation of [the planar result](plane.md) with $b$ fixed and $k/N\to\rho$. The starting configurations here may be arbitrary with that number of particles. Denote by $\langle\cdot\rangle$ expectation averaged in time over $[0,t]$, with no conditioning on survival. Recall $a_i=\langle X_i\rangle$, $A=\sum_i a_i$. We prove

$$
\max_i|a_i/\pi_i-A|=o(1),\qquad \limsup A/Z\le\rho .
$$

## 1. Flow and energy

Treat particle counts, $a$ and $\pi$ as column vectors. Let $\Pi$ be the diagonal matrix of $\pi$, and set

$$
L=\Pi(I-Q),\qquad G=L^+ .
$$

The matrix $L$ is the symmetric graph Laplacian with conductances $h_i h_j/(4Z)$. Its inverse $G$ on the subspace orthogonal to constants is extended by zero on the constants. The following crude bounds suffice. For fixed $b$, $Z$ is of order $N$ by Riemann sums and $h_i\ge c_b/n$ because the nearest interior sites are at distance $1/(n+1)$ from the boundary. Each internal conductance is at least $c_b n^{-4}$. For a vector $v$ of mean zero connect a maximum to a minimum by a path of length at most $2n$. Then

$$
\|v\|_2^2\le N(\max v-\min v)^2
 \le C_b n^7 v^\top L v .
$$

Thus $\|G\|_{2\to2}=O_b(n^7)$.

Write $f=\Pi^{-1}a$. Integrating the mean drift of $\eta$ gives

$$
Lf=(I-Q^\top)a=\frac{\mathbb E_Q\eta(0)-\mathbb E_Q\eta(t)}{t}.
$$

The right side has Euclidean norm at most $2k/t$. Applying $G$ bounds $f$ minus its unweighted mean in maximum norm by $O_b(n^9/t)$. Since its $\pi$-weighted mean is $A$, this proves the first assertion.

Consider the energy $V=\eta^\top G\eta/2$. It lies between zero and $O_b(n^{11})$, using $\|\eta\|_2\le k$. For a jump $i\to j$ the increment uses $v_{ij}=e_j-e_i$. The linear part of the generator is

$$
-X^\top(I-Q)G\eta
=-X^\top\Pi^{-1}(\eta-k\mathbf1/N)
=-\sum_i X_i^2/\pi_i+\frac kN\sum_i X_i/\pi_i .
$$

The projection subtracts the **unweighted** mean $k/N$. The quadratic part averaged over time is

$$
\tfrac12\sum_{ij}a_iQ_{ij}\,v_{ij}^\top G v_{ij}
=A\,\mathrm{tr}(GL)+o(N)
=A(N-1)+o(N).
$$

Indeed $L=\tfrac12\sum_{ij}\pi_i Q_{ij}v_{ij}v_{ij}^\top$ and all quadratic forms here are nonnegative, so replacing $f_i$ by $A$ costs at most $\max_i|f_i-A|(N-1)$. The expected change in energy divided by $t$ is $o(1)$ because $t\ge n^{14}$. Averaging both parts therefore gives

$$
\frac1N\sum_i\frac{\langle X_i^2\rangle}{N\pi_i}
=\frac{k+N-1}{N}\frac AN+o(1).
\tag{33}
$$

In particular the unweighted average of $\langle X_i^2\rangle$ is bounded for fixed $b$ because $\max_i N\pi_i$ is bounded.

## 2. Local stationary laws

Take a subsequence realizing the upper limit of $A/Z$. Write $A/N\to a$ after further selection and

$$
z=\int_{[0,1]^2}h(u)^2\,du>0,\qquad
w(u)=h(u)^2/z .
$$

Since $Z/N\to z$ and $N\pi_i=w(i/(n+1))+o(1)$ uniformly, the first assertion gives $a_i=a w(i/(n+1))+o(1)$ uniformly.

Choose a site $I$ uniformly in the square and a time uniformly in $[0,t]$, independently of each other and of the process. Consider the pair given by $I/(n+1)$ and the configuration at that time viewed from $I$, padded by empty sites outside. By (33), the second moment of the total count at each fixed offset is uniformly bounded because $\eta_i^2=X_i^2+S_i$ with $S_i$ the sleeper indicator. Tightness on the countable product gives a further subsequential limit $du\,\nu_u$. The conditional measures are translation invariant almost everywhere. Indeed shifting the site by a fixed offset discards a vanishing fraction of sites and changes the macroscopic position by $o(1)$. Test against continuous functions of this position and cylinder indicators. Uniform integrability and the uniform approximation to $a_i$ give

$$
\mathbb E_{\nu_u} X_0=a w(u)\quad\text{for almost every }u .
\tag{34}
$$

The $\nu_u$ are stationary for the original infinite-plane dynamics almost everywhere. This is the two-dimensional version of the argument in [PC-11501, current §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/blob/b1b08723559e6812f1e362f606273d8e0a2cf49c/current.md#2-stationarity-in-a-local-limit). We detail the applicability here.

Advancing the observation by any fixed time $s$ changes the pair law by at most $2s/t$ in tests bounded by one. Couple the initial pairs for this advance to converge almost surely, by the Skorokhod representation theorem on the product of the square and the configuration space. Use the same independent future rank clocks and sleep clocks in all processes as in [PC-11498, finite-time continuity](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/invariant.md#1-local-continuity-in-finite-time), choosing jump directions with a common uniform mark and a fixed ordering of the four neighbours. The finite kernel viewed from $I$ converges locally to the ordinary one almost surely because the limiting macroscopic point is interior. Initial expected count discrepancies vanish at fixed offsets by uniform integrability. The expected initial counts at all offsets are bounded by $k/N$ by random centring, and the expected count suprema through $s$ are bounded by $C e^{4s}$ by ignoring departures in the arrival inequality and using four neighbours. This applies also to the limit and to a random centred kernel, extended arbitrarily by nearest-neighbour transitions outside the finite box, which remains empty there.

At a fixed offset the expected number of matched departures choosing different directions tends to zero by dominated convergence. The mismatch rate is bounded by the conditional mark disagreement probability for the two kernels times the active count in the single limiting process. That probability tends to zero and the latter process has integrable count supremum. For unmatched departures the rate is the absolute active-count discrepancy, and each jump changes the discrepancy at either endpoint by at most three. A mismatched sleep has rate bounded by $\lambda$ times the state discrepancy and can change it by at most two, measuring state discrepancy as the sum of absolute differences of active and sleeper counts. Common jumps in the same direction cannot increase it. Iterating the resulting integral inequality as in the cited proof to depth $R$ bounds the expected discrepancy at each fixed site through $s$ by a term tending to zero at fixed $R$, plus $C_s(C_\lambda s)^R/R!$ from the uniform moment bound. Let $R\to\infty$ to identify the evolved limit jointly with the position. Testing against continuous functions of position and a countable class of cylinder indicators, first for rational $s$ and then using right continuity, gives stationarity almost everywhere.

## 3. Equality forces a bound at the centre

We use [PC-11498, density §§1–2 and equation (6)](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/density.md) for the original symmetric dynamics. A translation-invariant stationary law with finite second moment may be conditioned on spatial density $m$, preserving these invariances almost everywhere since the limiting density is conserved. Its conditional active second moment is $(1+m)$ times its conditional mean activity. Below $m=\rho$ this mean activity vanishes by subcritical fixation after waking all particles, using [Rolla, Sidoravicius and Zindy](https://arxiv.org/pdf/1707.06081). Thus

$$
\mathbb E X_0^2\ge(1+\rho)\mathbb E X_0.
$$

Equality forces all positive mean activity to come from density exactly $\rho$ and therefore implies $\mathbb E X_0\le \rho$.

The weights $N\pi_I$ converge almost surely to $w(u)>0$ in the coupling of §2. By Fatou's lemma, (33) and (34),

$$
(1+\rho)a
\ge \int_{[0,1]^2}\frac{\mathbb E_{\nu_u} X_0^2}{w(u)}\,du
\ge (1+\rho)\int_{[0,1]^2}\frac{a w(u)}{w(u)}\,du
=(1+\rho)a .
$$

Indeed the first inequality ensures finite second moments almost everywhere, so the stationary inequality gives the second. Hence equality holds in the stationary inequality almost everywhere. On the central square where $h=1$, a set of positive area at each fixed $b$, the mean activity in (34) is $a/z$. It follows that $a/z\le \rho$, proving the second assertion of (27).
