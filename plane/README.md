# Subexponential relaxation in the plane

A partial result for [PC-11500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11500) and [Dickman, Rolla and Sidoravicius, Problem 5](https://users.ime.usp.br/~leorolla/papers/arwchalenges-JSP-138-126.pdf#page=14).

**At every positive Poisson density, the planar probability of late activity has zero exponential rate.** This rules out purely exponential decay even at arbitrarily small positive density. It strengthens the [earlier estimate on the rate near the threshold](../critical.md) in dimension two. No assumption on stationary activity at the critical density is required.

Start symmetric activated random walk on $\mathbb Z^2$ with iid Poisson active counts of mean $\zeta>0$. Active particles jump to uniform neighbours at rate one and sleep at rate $\lambda>0$ when alone. Arrivals wake sleepers. Let $X_0(t)$ be the number of active particles at zero and $T_0$ the last time there is activity there. Then

$$
\lim_{t\to\infty}\frac{-\log\Pr_\zeta(X_0(t)>0)}{t}
=\lim_{t\to\infty}\frac{-\log\Pr_\zeta(T_0>t)}{t}
=0 .
$$

At subcritical density the probabilities tend to zero by fixation. Their sharp decay scale is still open. In particular the result leaves open a rate proportional to $t/\log t$ in the negative logarithm.

## Argument

Confine the dynamics in a square using a jump kernel built from a logarithmic function. The square grows much more slowly than the diffusion length. The planar walk spends enough time revisiting the square that forbidding any outside visits costs only a subexponential factor. The corresponding internal cost requires more work.

* [Survival](survival.md) shows that the modified system is very likely to remain active over the observation period for a suitable sequence of densities approaching the critical one from above.
* [Mean activity](current.md) bounds the average jump rate near the peak of the profile. A weighted moment identity forces the activity observed in stationary limits to come from density exactly at the threshold.
* [Main proof](plane.md) estimates the path cost by the mean activity and the Dirichlet energy of the profile. This energy can be made arbitrarily small, with the time limit taken first.

## Verification and credit

This question has expert review. In this directory run the [finite diagnostics](verify.py) with the Python 3 standard library.

~~~sh
python3 -IB -W error verify.py
~~~

See [recorded results](check.txt), [research and verification notes](log.md) and [licensing](../LICENSE.md). Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks.
