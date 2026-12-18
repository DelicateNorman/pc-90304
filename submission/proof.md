# Shadow tomography with few deviations from predictions

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90304 / Partial solution / 18 December 2026

## 1. Results

Given $M\ge2$ effects $0\le E_j\le I$ and $0<\varepsilon<1/4$,
we estimate $\mu_j=\operatorname{Tr}(\rho E_j)$ simultaneously
to accuracy $\varepsilon$, with probability at least $2/3$.
As in [1], the strategy may depend on the list, not on the
unknown state $\rho$. Write $L=\ln(2M)$.

Suppose numbers $b_j\in[0,1]$ are given with the list and,
for every state in the model,
$$
     \#\{j:|\mu_j-b_j|>\varepsilon/32\}\le s .                 \tag{1}
$$
The exceptional indices need **not** be given. One can take
the model to be all density matrices and (1) to be a property
of the list. State promises work as well.

**Theorem 1.** There is a single collective POVM and decoder
as in [1] using
$$
 O\!\left(\frac{L+\sqrt s}{\varepsilon^2}\right)              \tag{2}
$$
copies, and another using
$$
 O\!\left(\frac{L[1+\ln(1+s/L^2)]}{\varepsilon^2}\right).     \tag{3}
$$
Thus the requested order holds for $s=O(L^2)$. The first
strategy works even with adaptive choices of effects and
predictions under the path condition in §2. We also prove
a variance-sensitive bound. The second uses the list in
advance and need not be efficient.

Examples include pairwise anticommuting Hermitian involutions
converted to effects, at precisions $\varepsilon\gtrsim 1/L$,
and effects of bounded total mass as specified in §7.
Section 7 also shows the order in the sparse regime cannot in
general be reduced, even for commuting lists with a state promise.

For $s=M$, (3) recovers the order of the previously known
squared-logarithm bound [2,3], i.e. $O(L^2/\varepsilon^2)$.
We do **not** resolve unrestricted PC-90304.

\newpage

## 2. Adaptive theorem and the measurement

Write $v_j=\operatorname{Tr}(\rho E_j^2)-\mu_j^2$ and define
$$
 B=\sum_{j:\,|\mu_j-b_j|>\varepsilon/16}
                         (v_j+\varepsilon\sqrt{v_j}).          \tag{4}
$$
The threshold differs from (1) to leave room for screening.
For adaptive queries each pair $(E_j,b_j)$ may be chosen
using the previous outputs.

**Theorem 2.** Suppose $B\le B_0$ along every path for the
state in question. On $n$ copies, for $t=n\varepsilon^2$
above an absolute constant, the strategy below satisfies
$$
 \Pr\{\text{any error}>\varepsilon\}
            \le C\left(B_0/t^2+M e^{-ct}\right)               \tag{5}
$$
with absolute positive $C,c$. The strategy does not use the
state or $B_0$. For any fixed desired failure probability
this gives $n=O((L+\sqrt{B_0})/\varepsilon^2)$,
including (2) since $v_j\le1/4$. The path condition counts
actual deviations, not how often the algorithm announces one.

We use the empirical observable and compact noise of Chen,
O'Donnell, Pelecanos and Wright [4, §§3,5]. We change both
the measured function and the potential used to charge errors.
Fix a smooth real function $\chi$, equal to one on
$[-1/8,1/8]$, zero off $[-1/4,1/4]$, with $0\le\chi\le1$.
For a query $(E,b)$ on the **same** register of $n$ copies put
$$
 X=\frac1n\sum_{a=1}^n E^{(a)},\qquad
 h_b(x)=x-(x-b)\chi((x-b)/\varepsilon),\qquad Y=h_b(X).
$$
Thus $h_b$ is exactly flat near $b$ and $|h_b(x)-x|\le
\varepsilon/4$. For $\omega=\varepsilon/8$ use the Kraus
density on the real line
$$
 K_y=\phi_\omega(yI-Y),\qquad
 \phi_\omega(z)=\omega^{-1/2}\cos(\pi z/(2\omega))
                          \mathbf1_{\{|z|\le\omega\}} .
$$
Measure and report $y$ rounded to the nearest grid point in
$[0,1]$ of mesh at most $\varepsilon/8$, including both
endpoints. Use just the rounded answer for future decisions.

\newpage

The normalization $\int K_y^2dy=I$ follows by diagonalization.
One can directly use the finite instrument integrating
$K_y(\cdot)K_y$ over each rounding cell. Since $y$ is within
$\varepsilon/8$ of $[0,1]$ on the support, endpoint clipping
also changes it by at most $\varepsilon/8$. If a reported
answer differs from $\mu$ by more than $\varepsilon$, its
post-measurement state is supported on
$$
                       |X-\mu I|>\varepsilon/2.               \tag{6}
$$
Indeed on a contributing eigenvalue the three error allowances
sum to at most $\varepsilon/2$. For a fixed list the whole
finite sequence is one POVM indexed by the rounded records:
compose the instruments and pull back the identity. This
does not require access to any purification.

## 3. Excitation levels and a spectral tail

Purify $\rho$ to a unit vector $\psi$ on a system and reference,
and extend each effect by the identity on that reference.
Write $P=|\psi\rangle\langle\psi|$, $Q=I-P$ and
$K=\sum_a Q^{(a)}$. The initial state $\psi^{\otimes n}$
is at level zero of $K$. Let $\Pi_k$ denote the level-$k$
projector and $\Pi_{\le k}$ the sum through that level.
These are analysis tools only. Use operator norm below.

For the centered effect $A=E-\mu I$ write
$$
 X-\mu I=R+R^*+D,\quad
 R=n^{-1}\sum_a(QAP)^{(a)},\qquad
 D=n^{-1}\sum_a(QAQ)^{(a)} .
$$
The three terms raise, lower or preserve level. Since
$\|QAP\|=\sqrt v$ and $\|A\|\le1$,
$$
 \|R\Pi_k\|\le\sqrt{v(k+1)(n-k)}/n,\qquad
                       \|D\Pi_k\|\le k/n .                   \tag{7}
$$
For the first inequality decompose into subsets of excited
sites. Each resulting subset of size $k+1$ has $k+1$ possible
predecessors. Apply squared Cauchy–Schwarz to their sum, then
count each input subset $n-k$ times. For the second inequality
only the $k$ excited sites contribute on a given subset.
These estimates are valid without permutation symmetry.

\newpage

**Lemma 3.** There are absolute $\kappa,c>0$ such that for
$\ell=\lfloor\kappa t\rfloor$ and sufficiently large $t$,
$$
 \left\|\mathbf1_{\{|X-\mu I|\ge\varepsilon/16\}}
                              \Pi_{\le\ell}\right\|\le e^{-ct}. \tag{8}
$$

Indeed (7) and orthogonal ranges for distinct levels of any
one shift give
$\|(X-\mu I)\Pi_{\le k}\|\le3\sqrt{(k+1)/n}$ for $k<n$.
Each multiplication increases the maximum level by at most one.
For example, take $\kappa=2^{-16}$; for $k<2\ell$ this bound
is at most $\varepsilon/32$ since $3\sqrt{2\kappa}<1/32$.
Hence $\|(X-\mu I)^\ell\Pi_{\le\ell}\|\le(\varepsilon/32)^\ell$.
The spectral theorem now bounds (8) by $2^{-\ell}$.
This is an operator estimate on a subspace, not concentration
under an independence assumption on the current state.

## 4. A bounded potential

Choose $f$ smooth with $0\le f\le1$, $f(0)=0$ and $f(x)=1$
for $x\ge1$, with bounded first two derivatives. Set
$$
                 V=f(K/\ell),\qquad W=I-V .
$$
In particular $W=\Pi_{\le\ell} W\Pi_{\le\ell}$.
The cost of a subnormalized state $\tau$ is
$\operatorname{Tr}(V\tau)$. Initially it is zero. For every
bad answer (6) and (8) imply
$$
               \operatorname{Tr}(V\tau)\ge
                    (1-e^{-2ct})\operatorname{Tr}\tau          \tag{9}
$$
on the post-measurement state: use the adjoint of (8).

Let $\Phi^*(B)=\int K_y B K_y\,dy$. If $|\mu-b|\le
\varepsilon/16$, $Y$ equals $bI$ on the spectral region
$|X-\mu I|<\varepsilon/16$. It follows that
$$
                       \|\Phi^*(V)-V\|\le4e^{-ct}.            \tag{10}
$$

Indeed, denoting that spectral region's projector by $G$,
we have $\Phi^*(GWG)=GWG$ and
$\|W-GWG\|\le2\|(I-G)\Pi_{\le\ell}\|\le2e^{-ct}$.
Use unitality and contractivity on Hermitian matrices. The
flat top of the **potential** is crucial here: arbitrary
components at high excitation levels need no separate tail
estimate for the input of this step.

\newpage

## 5. Drift for an arbitrary query

**Lemma 4.** Uniformly over queries,
$$
               \|\Phi^*(V)-V\|
                 \le C\frac{v+\varepsilon\sqrt v}{t^2}.       \tag{11}
$$

**Level calculation.** First we prove
$$
 \|[X,[X,V]]\|\le C\frac{v+\sqrt{v\ell/n}}{n\ell}.           \tag{12}
$$
Put $R_+=R$, $R_-=R^*$ and
$g_a(k)=f(k/\ell)-f((k+a)/\ell)$ for $a=\pm1$.
Use the smooth extension on the real line, including at
endpoints where the actual shift is zero. Then
$$
 [X,V]=\sum_{a=\pm1} R_a g_a(K),\quad
 [X,R_a g_a(K)]=[X,R_a]g_a(K)+R_a[X,g_a(K)] .
$$
The functions $g_a$ are $O(1/\ell)$ and their first
differences are $O(1/\ell^2)$. They and these differences
vanish for $k>\ell+2$.

For the first term, $[R_{-a},R_a]$ has norm at most $2v/n$
since distinct sites commute. Also $[D,R]$ is
$n^{-2}\sum_j (QAQAP)^{(j)}$ by $PQ=0$; its single-site
factor has norm at most $\sqrt v$ and raises the level.
Thus by the same counting as (7), for either sign
$$
         \|[D,R_a]\Pi_{\le\ell+2}\|
                  \le C\sqrt{v\ell/n}/n .
$$
Here the adjoint shift uses the estimate one level lower.
Multiplying by the bound on $g_a$ gives the desired order.

For the second term expand $[X,g_a(K)]$ in the same way
as $[X,V]$. Each summand is now two shifts times a second
difference supported on levels through $\ell+2$. Each shift
there (allowing one extra level) has norm at most
$C\sqrt{v\ell/n}$ by (7). The resulting bound
$Cv/(n\ell)$ proves (12). The argument includes $v=0$,
when all shifts vanish.

\newpage

**Flattening.** The replacement of $X$ by $h_b(X)$ costs
only a constant in (12). Here are details to avoid assuming
that scalar Lipschitz functions automatically give the needed
operator bound. Put $a(u)=u\chi(u)$ and
$U=(X-bI)/\varepsilon$. For any matrix $B$, Fourier inversion
and the commutator formula for exponentials imply
$$
 \begin{aligned}
 \|[Y,B]\|&\le\|[X,B]\|+\varepsilon\|[a(U),B]\|\\
 &\le \left(1+(2\pi)^{-1/2}
                     \int |s\widehat a(s)|\,ds\right)\|[X,B]\|.
 \end{aligned}
$$
We use the unitary Fourier transform; the integral is finite
by smooth compact support. Indeed
$\|[e^{isU},B]\|\le |s|\,\|[U,B]\|$
by integrating unitary conjugation. Apply the displayed bound
twice, using $[X,[Y,V]]=[Y,[X,V]]$ since $[X,Y]=0$.
This proves $\|[Y,[Y,V]]\|\le C\|[X,[X,V]]\|$.

**Unconditional channel.** As in [4, §5.3], the channel
averaged over the reports is a mixture of conjugations:
$$
        \Phi^*(V)=\int |\widehat\phi_\omega(s)|^2
                                e^{isY}Ve^{-isY}\,ds .
$$
This follows entrywise in the eigenbasis of $Y$ by the
translation inner product formula (Plancherel). The density
is even, has mass one and second moment
$\|\phi_\omega'\|_2^2=\pi^2/(4\omega^2)$. There are no delta
terms in the weak first derivative since the cosine vanishes
at the endpoints. Taylor expansion with integral remainder
for the conjugation therefore gives
$$
          \|\Phi^*(V)-V\|
                \le\frac{\pi^2}{8\omega^2}\|[Y,[Y,V]]\|.
$$
Substitute (12), $\ell\asymp t=n\varepsilon^2$ and
$\omega=\varepsilon/8$ to obtain (11).

The two flat regions have different jobs. The measured scalar
function makes the instrument act trivially near the prediction
on average. The bounded potential makes this useful uniformly
over all conditional states, without summing high-level mass
over $M$ rounds.

\newpage

## 6. Telescoping and screening

**Proof of (5).** Stop the analysis tree at the first inaccurate
report or after all $M$ answers. At a live node of state
$\sigma$ (trace equal to its path probability), the total cost
of its children minus its cost is
$\operatorname{Tr}((\Phi^*(V)-V)\sigma)$. Use (10) if
$|\mu-b|\le\varepsilon/16$ and (11) otherwise. Summing over
nodes amounts to taking the expectation of the sum of these
bounds along a stopped path. By nonnegativity the path budget
also applies to its prefixes. Thus the total leaf cost is at
most $C(B_0/t^2+M e^{-ct})$. Every bad leaf costs at least
half its probability by (9) for sufficiently large $t$. This
proves Theorem 2, including feedback. Classical randomization
can be included by conditioning on the random seed.
In particular the same strategy works at any state with the
stated budget, whether or not the promise holds elsewhere.

**Proof of (3).** For a fixed list, consider a finite subset
of the promised states and an arbitrary prior on it. We use
Grewal et al. [2, Algorithm 1 and Lemma 4.3]. For clarity,
at accuracy $\eta=\varepsilon/32$ their estimator uses
$O(L/\varepsilon^2)$ copies and predicts the expectations
of one label sampled from its measurement output, always
within the finite family. Except on a set of input labels of
prior mass at most $1/40$, each fixed coordinate has conditional
probability at most $1/8$ of error greater than $\eta$.
Indeed choose their $T$ with $2M e^{-T/128}\le1/40$ and take
a union bound over the **conditional** failure probabilities.

Set $u=\lceil L^2\rceil$ and
$$
              R=\max(1,\lceil\log_8(40(1+s/u))\rceil).
$$
Use $R$ independent runs on fresh copies. Shortlist an index
if at least one prediction differs from $b_j$ by more than
$\eta$. The shortlist has size at most $Rs$ by (1), since
every predicted label belongs to the promised family.

For a good input, any index with $|\mu_j-b_j|>2\eta$ has
probability at most $8^{-R}$ of being missed. Its omission
requires all the runs to err on this index. There are at
most $s$ such indices, so their expected missed count is at
most $s8^{-R}\le u/40$. Markov's inequality bounds the
probability of missing more than $u$ by $1/40$.

\newpage

Conditionally on this shortlist, still on fresh copies, do both
of the following with failure budgets $1/40$ each.

1. Estimate the shortlisted effects by [2, Theorem 1.1] or
   [3, Theorem 1.2], using $O(\varepsilon^{-2}
   \ln^2(2+Rs))$ copies.
2. Apply Theorem 2 to its complement with $B_0=u$,
   using $O(\varepsilon^{-2}L)$ copies. This budget suffices
   whenever the missed count is at most $u$ by (4).
   No identification of the missed indices is needed.

Use accuracy $\varepsilon/2$ in step 1 and the stated accuracy
$\varepsilon$ in step 2. Empty lists require no measurement;
singletons can also be padded by repetition. Conditional on
the input, the fresh registers still have product law. Including
the prior exceptions and excess missed count, total average
failure is at most $1/10$.

This has the budget in (3). Indeed $R=O(1+\ln(1+s/L^2))$.
Assume $s\le M$ without loss. Then $\ln^2(2+Rs)=O(LR)$:
for $s\le L^4$ use $\ln^2(2+L)=O(L)$; otherwise
$\ln s\le 2\ln(s/L^2)$ and $\ln s\le L$.

**One POVM for all states.** Pad to a fixed integer budget.
Use the same grid of mesh at most $\varepsilon/8$ in every
coordinate, rounding the estimates of step 1 as well (its
accuracy slack permits this). Thus the decoder is always
the identity on the same finite output alphabet. The
average-case construction above gives a POVM in this common
space for each prior. The set of POVMs is compact convex
in finite dimension. For the finite input set the vector of
failure probabilities is affine and continuous in the POVM.
By finite minimax (equivalently separation of that convex
set of vectors from the lower box), one POVM attains failure
at most $1/10$ at every point of the finite set. Compare
[3, §5.1].

For each individual allowed input, the constraint on the POVM
is closed: the inaccurate output set for this input is fixed.
We just proved the finite intersection property for these
closed subsets of the compact POVM space, so their whole
intersection is nonempty. This works even for a nonclosed
state promise and costs no factor for the size of a net.
This completes the proof of Theorem 1.

\newpage

## 7. Applications

**Anticommuting lists.** Let $A_j$ be pairwise anticommuting
Hermitian involutions, $E_j=(I+A_j)/2$ and $b_j=1/2$.
For $a_j=\operatorname{Tr}(\rho A_j)$ we have
$(\sum a_j A_j)^2=(\sum a_j^2)I$. Taking its square root in
norm and comparing with the expectation of $\sum a_j A_j$
gives $\sum a_j^2\le1$. Thus (1) holds for every state with
$s\le 256/\varepsilon^2$, so (3) gives
$$
 O\!\left(\varepsilon^{-2} L
      [1+\ln(1+(\varepsilon L)^{-2})]\right).
$$
In particular $\varepsilon\ge c/L$ for fixed $c>0$ suffices
for the order sought in [1]. No Pauli representation, bound
on $d$ or promise of a single nonzero expectation is needed.


**Bounded total mass.** Suppose $\sum_j E_j\le K_0 I$.
Take $b_j=0$. Since $v_j\le\mu_j$ and active indices have
$\mu_j>\varepsilon/16$,
$\varepsilon\sqrt{v_j}\le 4\sqrt\varepsilon\,\mu_j\le2\mu_j$
on them. Thus $B\le3K_0$ uniformly, and (2) with (4) gives
$O((L+\sqrt{K_0})/\varepsilon^2)$ copies without a
commutativity hypothesis. This uses variance, not just the
number of active indices, which could grow as $K_0/\varepsilon$.

**Lower bounds.** The order $\varepsilon^{-2}\ln M$ cannot
in general be improved even with $s=1$ as a state promise.
In dimension $2^M$ use diagonal coordinate effects for
$M$ independent bits. Under input label $j$, bit $j$ has
bias $1/2+a$ and the others bias $1/2$, with
$a=\min(3\varepsilon,1/2)>2\varepsilon$. Use baselines
$1/2$. An accurate estimate identifies $j$ by the largest
reported coordinate. Relative entropy in nats to the all-fair
law is at most $4a^2$ per copy by $\ln x\le x-1$. Any
measurement on the diagonal inputs is a randomized function
of the classical samples, so mutual information for a uniform
label is at most $4na^2$. Fano's inequality gives the claim
for $M\ge4$; for $M=2,3$ use binary testing and Pinsker
against the all-fair law (triangle inequality for total
variation).

\newpage

There is also a matching example **without a state promise**
in the anticommuting regime. Use $M$ qubits with
$A_j=Z^{\otimes(j-1)}\otimes X\otimes I^{\otimes(M-j)}$
in Pauli notation. They anticommute pairwise, are traceless
and are mutually trace orthogonal. For
$\rho_j=(I+2a A_j)/2^M$ the same expectation pattern holds
for the effects. Each state has relative entropy to $I/2^M$
equal to the binary divergence above by its two equal-rank
eigenspaces. The same information bound follows for collective
measurements by data processing against the product reference:
the average output relative entropy to a fixed reference
equals the mutual information plus the relative entropy of
the average output to that reference. Thus the logarithmic
copy order is necessary also in this family. This uses the
familiar identification obstruction; compare [2, §2.5.1]
and the general lower bound in [5].

## 8. Scope and relationship to prior work

The empirical measurement, excitation decomposition, compact
cosine kernel and first-error charging argument come from
[4]. Their general sequential bound in Theorem 1.3 depends
on $\sqrt M$. To charge only nontrivial deviations we
simultaneously flatten the response and cap the excitation
potential smoothly. Lemmas 3–4 allow a uniform bound after
arbitrary prior measurement histories. A sharp spectral cutoff
in the potential would not give the second-difference estimate
in §5.

The integral pretty good measurement in [2] controls marginal
errors for most states of the prior. It is used here to
construct a shortlist, not to supply simultaneous estimates
by itself. We use the existing general theorem [2,3] only for
that shortlist. The uniformity step uses the common alphabet
idea in [3]. The predictive condition in (4) does not follow
from a bound on the number of flags in a threshold algorithm:
a query near a transition can consume budget even when it
does not trigger an update.

Finally the sparsity need not hold for general lists.
Duplicating highly correlated effects can inflate the count
without making estimation harder. The bounds are sufficient
conditions; they do not imply a lower bound in terms of
that count alone. We leave the one-logarithm question for
arbitrary lists open.

\newpage

## References

1. Q. Qian, [Physics Commons PC-90304, proposal #2939](https://github.com/OpenRSI-Foundation/physics-commons/issues/2939) and [calibration program](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/shadow-tomography-dimension-free-copies/verify.py).

2. S. Grewal, A. Pelecanos, J. Spilecki, E. Tang and J. Wright, [Pretty good shadow tomography](https://arxiv.org/pdf/2610.06781v1), Theorem 1.1, §2.5.1, Algorithm 1 and Lemma 4.3.

3. F. G. Jeronimo, Q. Huang and L. Liu, [Dimension-Free Polylogarithmic Quantum Shadow Tomography](https://arxiv.org/pdf/2608.06345v3), Theorem 1.2 and §5.

4. S. Chen, R. O'Donnell, A. Pelecanos and J. Wright, [Online Shadow Tomography Matching the Classical Bounds](https://arxiv.org/pdf/2607.29686v2), Theorem 1.3, §3 and §5, in particular Definition 5.1 and Lemmas 5.3–5.4.

5. S. Aaronson, [Shadow Tomography of Quantum States](https://arxiv.org/pdf/1711.01053v2), Proposition 17 and Theorem 19.
