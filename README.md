# Late activity in activated random walk on the line and in the plane

A partial result for [Physics Commons PC-11500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11500) and [Dickman, Rolla and Sidoravicius, Problem 5](https://users.ime.usp.br/~leorolla/papers/arwchalenges-JSP-138-126.pdf#page=14).

**In the plane, the probability of late activity has zero exponential rate at every positive density.** This rules out purely exponential decay even at arbitrarily low density. [The planar proof](plane/README.md) confines the particles with a logarithmic profile. An energy identity at critical density controls the activity at the peak of that profile. With the additional finite-square estimate of [Titov, PC-12562](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), the [quantitative supplement](quantitative/README.md) gives the explicit probability lower bound $\exp(-Ct/\log\log t)$ for large $t$.

**On the line**, for fixed subcritical Poisson density, the negative logarithm of the probability lies between $ct^{1/3}$ and $C\sqrt t$ at large times. [The line proof](line/README.md) also bounds the constants at low density and relates the upper rate to activity in critical stationary laws. Near criticality the upper rate on the square-root scale vanishes at least as fast as the density gap to the power $3/2$ by the independent weighted argument below.

Both results hold for late activity and for activity at a prescribed observation time.

## Setting and weighted bounds near the threshold

Start symmetric nearest-neighbour activated random walk on $\mathbb Z^d$ from independent Poisson counts of mean $\zeta$, all active. Each active particle jumps at rate one and sleeps at rate $\lambda>0$ when alone. Arrivals wake sleepers. Let $T_0$ be the last time the origin is active, with value zero if it is never active.

Put $K_\lambda=\max_{j\in\mathbb Z,\,j\ge2} j(1-\lambda(j-2))$, which equals two for $\lambda\ge1/3$. For $d=1,2$ let $\rho=\zeta_c(d,\lambda)$ be the fixation threshold and take $0<\zeta<\rho$. Write

$$
\Delta=\rho-\zeta,\qquad
q=\frac{K_\lambda}{K_\lambda+\lambda(1-\rho)},\qquad
r_d(\zeta)=\limsup_{t\to\infty}
\frac{-\log\Pr_\zeta(T_0>t)}{t^{d/2}} .
$$

At every fixed sleep rate, the weighted argument gives

$$
\limsup_{\zeta\uparrow\rho}
\frac{r_1(\zeta)}{\Delta^{3/2}}
\le\frac{4\sqrt q}{\sqrt{3\rho}},
\qquad
\limsup_{\zeta\uparrow\rho}
\frac{r_2(\zeta)}{\Delta}\le\pi q .
$$

The parameters $\rho,q$ in each inequality belong to its own dimension. Both upper bounds also hold with $T_0>t$ replaced by the smaller event of an active particle at the origin at time $t$.

These are lower bounds on tail probabilities. The [planar supplement](plane/README.md) strengthens the second inequality to $r_2(\zeta)=0$ throughout the subcritical interval. Whether $r_1(\zeta)>0$ at any fixed subcritical density is open here, as are the precise decay scales. We give no estimate for dimensions three and higher.

Within the weighted argument there is also a conditional improvement. If at the critical density there is no stationary translation-invariant law of deterministic spatial density with positive mean activity and finite second moment, the displayed upper limit in that dimension is zero. See [the critical implication](critical.md#4-a-link-with-the-critical-stationary-state-question).

## Weighted argument

A modest increase in the initial particle density over a large region can keep its weighted mass above the critical level until the observation time. For a fixed density gap the region has diameter of order $\sqrt{t/\Delta}$. A killed-cube estimate excludes a stable endpoint retaining that much mass, even after allowing for the particles that entered across the boundary. The cost of the initial density increase is measured by Poisson relative entropy.

* [Weighted estimate](weighted.md) gives a profile-dependent bound at every subcritical density. It uses [PC-11498](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/tree/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3) for the killed-cube estimate, moment control and a coupling of cumulative departures.
* [Near-critical constants](critical.md) chooses a tent on the line and a regularized logarithm in the plane. It also proves optimality of the geometric factors within the specified class of weighted estimates.

## Reproduction and credit

This question has expert review. The [finite diagnostics](verify.py) use the Python 3 standard library.

~~~sh
python3 -IB -W error verify.py
~~~

Repeat the command in [line](line/README.md), [plane](plane/README.md) and [quantitative](quantitative/README.md) for the corresponding supplementary checks.

See [recorded output](check.txt) and [research and verification notes](log.md). Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks. See [licensing](LICENSE.md).
