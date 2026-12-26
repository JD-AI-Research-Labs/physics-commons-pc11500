# Two bounds for elapsed time on the line

This extends [PC-11500](../README.md) for rate-one symmetric jumps on the integer line, at fixed sleep rate $\lambda>0$. Use independent Poisson active counts of mean $0<\zeta<\rho=\zeta_c(1,\lambda)$. Write $X_0(t)$ for the active count at zero, $T_0$ for the last time of activity there, and

$$
L(\zeta)=\liminf_{t\to\infty}
\frac{-\log\Pr_\zeta(T_0>t)}{t^{1/3}},\qquad
R_1(\zeta)=\limsup_{t\to\infty}
\frac{-\log\Pr_\zeta(X_0(t)>0)}{\sqrt t}.
$$

We obtain $L(\zeta)>0$ throughout the subcritical interval. In the small-density limit we have the quantitative estimates

$$
\liminf_{\zeta\downarrow0}\frac{L(\zeta)}{\log^{2/3}(1/\zeta)}
\ge 3(c_*/4)^{1/3},\qquad
R_1(\zeta)\le 2\sqrt{2 A_* (\rho\log(\rho/\zeta)-\rho+\zeta)} ,
$$

where the second estimate holds for every $0<\zeta<\rho$. Here

$$
c_*=\frac{\pi^2}{128(1+2\log 2)}
\left(\frac{\lambda}{1+\lambda}\right)^2 ,
$$

and $A_*$ is the supremum of mean activity over translation-invariant stationary laws with almost sure density $\rho$ and finite second moment. If every such law is inactive, then $R_1(\zeta)=0$ for **every** fixed subcritical $\zeta>0$. This strengthens the earlier [near-critical conditional statement](../critical.md#4-a-link-with-the-critical-stationary-state-question).

Since activity at time $t$ implies activity after $t$ almost surely, both bounds apply to either event with the corresponding normalization. For fixed subcritical density the probability is between $\exp(-C\sqrt t)$ and $\exp(-ct^{1/3})$ for all large $t$. The gap between the powers remains open.

* [Diffusive confinement](confinement.md) uses a modified cut energy to control the average activity and cancel the two endpoint terms in the path likelihood.
* [Probability upper bound](tail.md) uses the uniform dependence on particle number in [PC-11501](https://github.com/JD-AI-Research-Labs/physics-commons-pc11501/tree/b1b08723559e6812f1e362f606273d8e0a2cf49c). The small-density estimate does not need the multiscale argument.
* [Cuts](cuts.md) verifies Shmalo's proof for the Poisson line. The cut estimate and its connection to the exponent $1/3$ are prior work as described in the catalogue.

Run the [finite checks](verify.py) in this directory with the Python 3 standard library.

~~~sh
python3 -IB -W error verify.py
~~~

See [recorded output](check.txt), [verification notes](log.md) and [licensing](../LICENSE.md). Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents performed the research, derivation, writing and checks.
