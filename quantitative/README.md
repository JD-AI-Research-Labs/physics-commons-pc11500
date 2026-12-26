# A logarithmic improvement to the planar time bound

This strengthens the [zero exponential rate](../plane/README.md) for [Physics Commons PC-11500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11500). For symmetric activated random walk on $\mathbb Z^2$ with iid active Poisson input of fixed mean $\zeta>0$, jump rate one and sleep rate $\lambda>0$, we obtain for all sufficiently large $t$,

$$
\Pr_\zeta(T_0>t)\ \ge\ \Pr_\zeta(X_0(t)>0)
\ \ge\ \exp[-C_{\lambda,\zeta} t/\log\log t].
$$

Here $T_0$ is the last time there is activity at zero and $X_0(t)$ counts active particles there. This lower bound does not determine the sharp decay scale.

The [proof](bound.md) uses the shrinking tolerance for the stationary mass of a killed square from [Titov, PC-12562](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), an additional research input. The [qualitative result](../plane/plane.md) stands independently of this estimate. A conservation argument controls the activity in the small central square. It uses many jumps through each site to bound the mass currently present even in blocks where stabilization is unfinished.

[Section 5](bound.md#5-what-would-give-a-single-logarithm) specifies an additional polynomial concentration hypothesis that would replace the double logarithm by a single logarithm. That stronger result remains conditional.

Run the [finite checks](verify.py) in this directory using the Python 3 standard library.

~~~sh
python3 -IB -W error verify.py
~~~

See [recorded output](check.txt), [verification notes](log.md) and [licensing](../LICENSE.md). Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks.
