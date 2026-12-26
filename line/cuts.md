# Why subcritical intervals have cuts

A cut is an edge with no jumps in either direction. For Poisson active input of mean at most $\bar\zeta<\rho$ on the line one has, on any specified string of $r$ consecutive edges,

$$
\Pr(\text{no cut})\le C e^{-cr}.
\tag{23}
$$

There is also a strictly positive probability for any specified edge to be a cut. Both statements hold for the stack limit of increasing killed boxes.

**Attribution.** This result and the multiscale proof below are due to Yitzchak Shmalo, [Proposition 5, equation (7), pinned source](https://github.com/yspennstate/activated-random-walk-cycle-variance/blob/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.tex#L349-L651). We verify the line argument here because the [PC-11500 catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11500) describes the corresponding time estimate as conditional. Only the Poisson line case is needed. Constants in this argument may depend on $\bar\zeta$ and $\lambda$.

## 1. Point sources at increasing distances

Use independent stacks of jumps and sleep attempts. Legal stabilization on any killed interval uses the same instruction counts regardless of the legal order. Allowing a sleeper to be forcibly awakened for a toppling gives an acceptable order. Any acceptable stabilization bounds ordinary legal instruction counts from above, hence also the number of jumps in each direction since it uses longer prefixes. See [Rolla §2](https://arxiv.org/pdf/1906.05037). Counts increase with the interval, which defines the stack limit.

Choose $\bar\zeta<a<b<\rho$. A pile of at most $aw$ particles placed at the centre of an odd interval of length $w$ sends any particle out with probability at most $C e^{-cw}$. By monotonicity take $\lfloor aw\rfloor$ particles and apply [Hoffman, Johnson and Junge, Proposition 8.7](https://arxiv.org/pdf/2406.01731#page=64). Except with this probability the line process stays within radius $\lfloor aw\rfloor/(2b)$, inside the interval for large $w$. Their density parameter is the threshold here by §§8.3.3–8.3.5 of the same paper and [Rolla, Sidoravicius and Zindy](https://arxiv.org/pdf/1707.06081).

For a candidate cut between zero and one put sources at $\pm g/2$ for a large even integer $g$. Continue on both sides with successive separations $g_j=\lceil(1+\gamma)g_{j-1}\rceil$, $g_0=g$, with $\gamma>0$ small enough that $\bar\zeta(1+2\gamma)<a$. For $g$ sufficiently large the ratio of adjacent separations is at most $1+2\gamma$ in either direction.

In each open gap gather particles at its two bounding sources by following the stack arrows until an endpoint is reached, forcing continuation through any sleep attempts. Leave original source particles in place. These acceptable moves can be made one label at a time in each gap, with the other labels waiting. For a finite set of gaps the paths finish almost surely. They are simple walks to absorption since successive arrows are fresh. The untouched stack tails remain independent with their original laws by sequential sampling. Each gap uses only its own interior.

For a source with adjacent spacings $u,v$, give it the largest odd box width $w\le\min(u,v)$ centred there. These boxes are disjoint. The gathered load including the original site count is Poisson of mean at most $\bar\zeta(u+v)/2$, by thinning with the linear hitting probabilities in each gap. This upper bound also holds conditional on the central open gap starting empty. For large $g$, the mean divided by $w$ is uniformly below $a$. Declare the source unsuccessful if the load exceeds $aw$ or its ordinary isolated stabilization on the remaining stacks sends any particle out of that box. The Poisson Chernoff bound and the pile estimate give failure probability at most $C e^{-cw}$, also under that conditioning.

If the central gap starts empty in its interior and all sources succeed, the candidate edge is a cut. To verify this on the line truncate at distant sources on each side, letting particles that reach either extreme source die. Gather in each gap and stabilize the interior piles in their boxes. No gathering crosses the candidate, no box contains both endpoints of the candidate, and successful stabilizations have no exits. The acceptable stabilization therefore gives zero jumps through the candidate in the legal process. Pass along an exhaustion by these intervals.

## 2. Simultaneous tests

For each source let its testing radius $R$ be one plus the farthest distance from the left endpoint of the candidate edge to its two incident closed gaps. Its failure uses only data within that radius. Geometric growth gives $R\le C_\gamma w$, and there are at most $2R+1$ possible sources at each radius. Thus at a given candidate the probability of some failure of testing radius $R$ is at most $C e^{-cR}$, also under the central emptiness condition. Choose and fix $g$ large enough that the sum of these conditional bounds is below $1/2$. Consequently the probability of success of the complete construction, or of any truncation checking only radii $\le s$ with $s\ge g$, is at least $p_0=\tfrac12\exp[-\bar\zeta(g-1)]$.

Place $N$ candidates at spacing $2s+3$ in the given string of $r$ edges. For $r$ sufficiently large at fixed $s$ take $r/(10s)\le N\le r/s$. The truncated tests are independent. Except on an event bounded by $C_s e^{-c_s r}$, at least $p_0N/2$ pass. If there is no cut, each passing centre has a larger failure ball of radius $R>s$. Select one such ball per passing centre, then greedily keep a largest ball and discard the intersecting ones until none remain. The kept balls are disjoint and their threefold enlargements cover all passing centres. Each enlargement covers at most $4R/s$ centres by the spacing. Thus the retained radii sum to at least $\kappa r$ for $\kappa=p_0/80$.

For a specified disjoint collection, the joint probability of failures is bounded by the product of $C e^{-cR}$ by independence of the underlying data. Sum over collections by multiplying each term by the upper factor $\exp(c(\sum R-\kappa r)/2)$ and then allowing all choices of at most one radius per candidate in the numerical sum. This gives

$$
e^{-c\kappa r/2}\left(1+\sum_{R>s} C e^{-cR/2}\right)^N .
$$

Since $\kappa$ is independent of $s$, choosing $s$ large and fixed gives an exponential bound in $r$. This proves (23).

## 3. Physical time

In a finite interval, realize the dynamics with independent instruction stacks and independent exponential clocks, allowing ineffective sleep attempts. Almost sure stabilization and the stack property identify the cuts with those from any legal schedule. Thus (23) holds for each string of interior edges in any killed interval by domain monotonicity. A positive lower bound on the chance of no exits through a specified end also follows by comparison with the full-line stack limit at that edge.

Take a limit of increasing killed intervals at each fixed time horizon. The local law of paths converges by the [finite-time continuity estimate of PC-11498](https://github.com/JD-AI-Research-Labs/physics-commons-pc11498/blob/23f84e740a79d31e64fcc07f3b5de2bbeed4ffc3/invariant.md#1-local-continuity-in-finite-time), since the Poisson first moments are bounded. The common-clock coupling gives agreement of the marked jumps in a fixed window with probability tending to one. Indeed matched ranks use the same jump marks and the expected number of unmatched jumps is bounded by integrated active-count discrepancies. The same proof applies to a half-line with a common killed edge. Consequently the estimates pass to finite horizons and then to infinite time by monotonicity of the crossing events.
