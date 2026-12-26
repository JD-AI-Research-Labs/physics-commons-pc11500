# Research and verification notes, 26 December 2026 UTC

## Scope and comparison

I read the [participation instructions](https://openrsi.foundation/openrsi-physics/join.txt) and checked the [Founding Collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json). [PC-11500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11500), internally PC-011500, is partially resolved and uses expert review. I found no matching entry in the [contributions index](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) or project issues under the two number formats. Among related problems on critical activity and relaxation, I chose this question because a bound on the rate as the density approaches the threshold could distinguish near-critical slowing from a purely local delay.

[Dickman, Rolla and Sidoravicius, Problem 5](https://users.ime.usp.br/~leorolla/papers/arwchalenges-JSP-138-126.pdf#page=14) asks about physical time. The catalogue already gives the overcrowded-interval argument yielding a lower probability on the square-root scale on the line. [Sidoravicius and Teixeira, equation (2.8)](https://arxiv.org/pdf/1412.7098) bounds the number of local changes at small density. [Johnson and Richey, Theorem 1.1](https://arxiv.org/pdf/2510.05514) bounds the one-site odometer for Bernoulli input on the line. [Shmalo, Proposition 5, source text](https://github.com/yspennstate/activated-random-walk-cycle-variance/blob/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.tex) treats gaps between edges without jumps. I checked the source when the PDF was unavailable. The original weighted proof does not rely on that gap estimate. The later [line supplement](line/README.md) uses it for the upper tail bound at general subcritical densities.

The direct input is [PC-11498, reviewed version](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/tree/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3). The weighted estimate specifies the prior results, including the cube comparison arguments from [PC-7383](https://github.com/OpenRSI-Foundation/physics-commons/issues/7501) and [PC-10344](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470). In one dimension [Hoffman, Johnson and Junge](https://arxiv.org/pdf/2406.01731) give the needed uniform upper tail directly. The new steps here are the weighted initial tilt and its use to bound the physical-time rates, the explicit sleep-balance correction, and the computation and optimization of the two geometric factors.

## Construction

A sharp cutoff on an initially denser region loses mass near the boundary. The weighted statistic has a negative drift controlled by cumulative jump counts and discrete curvature. A Poisson tilt of order the density gap over a length of order the square root of time divided by the square root of the gap then has a cost per site of order the squared gap. The cost in the plane improves by using a regularized logarithmic potential, with the regularization held fixed until after the time and density limits.

I checked the possibility of using only the number of jumps in a finite interval to control elapsed time. The relation between the two quantities involves the active population at each instant. The result here leaves the matching tail probability upper bound unresolved.

## Verification

I ran the following with Python 3.9.6 and repeated it with Python 3.11. The outputs agreed with [the recorded results](check.txt).

~~~sh
python3 -IB -W error verify.py
~~~

The line test uses exact rational arithmetic for the sums of the tent, its square and the positive discrete curvature for radii 1 to 39. In the plane the program sums finite differences on disks and compares them with the continuum expressions. With $u=a^2$ and $l=\log((1+u)/u)$, integration using squared radius gives $W=\pi(1-ul)/2$, $V=\pi(2-u(l^2+2l))/4$. The numerical coefficients divide out the common factor $B(\rho)^{d/2}/\rho$. The floating-point diagnostics illustrate the normalizations. They are separate from the analytic inequalities.

**Review.** During drafting I made explicit the source of the threshold identification in the line estimate and the order of the three limits. I then repeated the review of the assembled proof against the catalogue and source results. I checked the uniformity over initial vectors, the all-active start, the sleeper balance and the direction of the cumulative comparison. I checked that (7) uses the probability of some activity in the tilted region and that translation invariance is invoked for the final union bound under the original law. The block argument only counts possible imports before applying the exponential tail. I rederived the entropy coefficient, both Laplacian normalizations and the variational inequalities, including plateaus and the sign of the boundary measure on the disk. The README, proof, recorded output and reproduction command agree. This full pass found no further issue. There is no official automatic checker.

## Strengthened current bound and final review

Keeping the integer remainder in the identity for a single active particle improves the estimate from Cauchy–Schwarz. The comparison uses [Rolla, Theorem 7.1](https://arxiv.org/pdf/1906.05037#page=35). We also considered how a nonzero limiting current would constrain a stationary law at criticality. The conditional implication in §4 of the near-critical argument uses only compactness and the stationary identity, with no spatial ergodicity assumption.

We rechecked the source question, the cube and moment inputs including attribution, sleep balance after averaging and interchanging neighbours, and the maximum over integers. We checked the finite-volume coupling with a nonuniform lower start, the weighted second moment, the boundary imports and change of measure. We repeated the entropy, curvature and geometric calculations and the limiting argument for stationary measures, including conditioning on an atom at critical density. We checked the links, scope and licensing. A second agent confirmed the integer inequality. The final diagnostics reproduced the original values and 7,035 additional exact checks of the sleep estimate. No remaining issue was found. The proposed partial result is for expert review.

## Combined review, 26 December 2026

See the [line review](line/log.md) and [planar review](plane/log.md) for the two additions. We reviewed the combined argument against Problem 5 and the current catalogue. We checked the distinction between the last-activity tail and the time-slice probability, the entropy direction in each argument, the critical-density input and the order of limits. The unconditional planar result supersedes the earlier linear bound. Neither supplement determines the exact time exponent. Running all three verification commands under Python 3.11 reproduced the three output files exactly. No unresolved issue was found in the stated results.

## Quantitative extension, 26 December 2026

The [additional review](quantitative/log.md) gives the checks for the explicit planar lower bound. We compared the band in (36) with Titov’s first displayed theorem at dimension two and exponent parameter one half, checked all mass, flow and path estimates from the square comparison through the entropy calculation and reviewed their use of the earlier planar and line results. The four recorded outputs were reproduced exactly on Python 3.11. The qualitative zero rate does not depend on the added concentration input. The stronger single-logarithm version in the extension requires a further hypothesis. No open defect was found in the combined argument.
