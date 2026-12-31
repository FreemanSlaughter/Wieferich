# Wieferich density research drafts

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The [base-3 draft](output/pdf/base3.pdf) **more than doubles both of Koide’s lower bounds** for the density of non-Wieferich primes. The [height and progressions draft](output/pdf/height.pdf) extends the [base-5 argument](output/pdf/base5.pdf) to the complementary pair of classes, **doubling the proposed overall lower bound to 5.7587%**. The drafts use no conjectural assumptions. The numerical certificates use exact arithmetic, and the proofs await independent review. Density zero for Wieferich primes at any fixed integer base greater than one remains open here.

## Lower bounds for non-Wieferich primes

| Base and density | Earlier lower bound | Proposed lower bound | Earlier result |
| --- | ---: | ---: | --- |
| 3, natural | 3.0467% | **6.53491%** | [Akihiro Koide, Theorem 1.1](https://doi.org/10.6084/m9.figshare.35491330.v1) |
| 3, weighted | 5.0390% | **10.317538%** | [Akihiro Koide, Theorem 1.1](https://doi.org/10.6084/m9.figshare.35491330.v1) |
| 5, natural | 2.05% | **5.7587%** | [Vitaliy Ogarko, Theorem 1.1](https://doi.org/10.5281/zenodo.25727924) |

Natural lower density uses all primes in the denominator. For base 5 the disjoint pairs of residue classes each contribute more than 2.87935% of all primes, and the combined weighted lower bound is **9.8175%**. Weighted density uses the sum of $(\log p)/p$ over the indicated primes up to $X$, divided by $\log X$. The comparisons are between lower bounds. They do not assume that the densities exist.

## Non-Wieferich primes in arithmetic progressions

For base 2 the [progressions draft](output/pdf/progressions.pdf) proposes a natural lower density greater than **1.466% within each individual reduced class modulo 12**. The lower bound within each of the two classes modulo 4 is **5.286%**. Here the denominator counts primes in that same progression. The proof uses a signed interpolation grid and moving interval endpoints. See the [source, weighted bounds and reproduction instructions](progressions/) and [verification log](progressions/verification.txt). The results await independent review.

For base 3 the [height and progressions draft](output/pdf/height.pdf) gives more than **4.782% within each reduced class modulo 6**. For base 5 the new argument covers the pair $\{2,3\}$ modulo 5, complementing the earlier pair $\{1,4\}$. The proposed natural lower bound within each pair is **5.7587%**. This leaves the individual classes modulo 5 unresolved. See the [source and verification instructions](height/) and [log](height/verification.txt).

## Positive valuations at base seven

The [Smith levels and sparse harmonic grids draft](output/pdf/levels.pdf) reduces the gap in the signed base-seven comparison from **0.532472 to 0.529876**. An additional pairing supplies the improvement. The new counts also show why further gains from counting each positive exponent once are limited. At the prime 7 itself, all exponents are strictly negative on a sequence of matrix sizes with relative gaps tending to zero.

For the [earlier three-grid example](output/pdf/compensation.pdf) at $p=491531$, $m=140000$, $s=5$, the new argument gives at least **104881 Smith exponents exactly one**. For arbitrary fixed bases and reduced progressions, fewer grids lower the asymptotic leading coefficient in the height bound from $51/128$ to $2015/6912$. Positive lower density at seven and the general progression problem remain open here. See the [proofs and reproduction instructions](levels/) and [verification log](levels/verification.txt).

## Upper bounds for Wieferich primes

Taking complements gives the bounds below. For base 2 the [reflected determinant argument](output/pdf/reflected.pdf) lowers [Ogarko’s upper bound](https://arxiv.org/abs/2612.36233v2) from 0.663232425 to **0.6632319065888**.

| Base | Upper bound | Document |
| --- | --- | --- |
| 2 | **0.6632319065888** | [Reflected classes](output/pdf/reflected.pdf) · [Certificate](output/verification-reflected.txt) |
| 2 | 0.6632321441158 | [Nonsymmetric determinants](output/pdf/extension.pdf) · [Collected proofs](output/pdf/base2-collection.pdf) |
| 2 | 0.663232301874 | [Short note](output/pdf/base2.pdf) |
| 2 | 0.663232301768 | [Short note and supplement](output/pdf/base2-with-supplement.pdf) |
| 3 | **0.9346509** | [Base-3 note](output/pdf/base3.pdf) |
| 5 | **0.942413** | [Height and progressions](output/pdf/height.pdf) · [Checks](height/verification.txt) |
| 5 | 0.9712065 | [Base-5 note](output/pdf/base5.pdf) · [Verification](BASE5.md) |

## Weighted moments of Fermat quotient characters

[Prime averages and the phase of a fixed base](output/pdf/phases.pdf) gives a test for **density zero at a single fixed base** $a$. For each prime $p$, let $F_{p,a}$ be the mean of the weighted second moment over the nonprincipal even twists with $\operatorname{Re}\psi(a)>0$. This selects approximately half the twists. If $W_a(X)$ counts Wieferich primes to base $a$, the draft obtains

$$
\frac{1}{\pi(X)\log X}\sum_{p\le X} F_{p,a}
= 2+2C_a\frac{W_a(X)}{\pi(X)}+o(1),\qquad C_a>0.
$$

A sharp upper bound of $2+o(1)$ on the left is therefore equivalent to density zero for $a$. Theorem 2 bounds the mean error for phase arcs by $Q^{-9/20+o(1)}$. Theorem 4 improves the exponent from $1/4$ to $9/20$ for intervals of consecutive twists after separating the original moment. Its contribution remains exactly $\mathcal M_p/J$ for intervals of length $J$ starting at the principal character.

Theorem 5 gives $\mathcal M_p\ll p^{1/4}(\log p)^{1/4}/\sqrt{K_{0.12}}$ for the **original untwisted family**, where $K_\alpha$ counts positive reduced fractions $u/v$ of height at most $p^\alpha$ with equal Fermat quotients. This raises the earlier height exponent from $0.001$ to $0.12$ and uses the full count. A logarithmic bound for the original prime mean remains open.

Theorem 6 works directly with the original family near $\Re s=1$. For any fixed $\beta>0$, put

$$
H_p^*=\sum_{\substack{\ell\le(\log p)^\beta\\ \ell\ \mathrm{prime},\ \ell\ne p\\ q_p(\ell)\ne0}}\frac1\ell.
$$

The prime mean of $\mathcal M_{1,p}$ is $o(\log\log X)$ **if and only if** for every fixed $C$ the primes with $H_p^*\le C$ have relative density zero. This criterion is unchanged by deleting any one fixed base. On the same line, combining the proposed bounds for bases 2, 3 and 5 lowers the multiplier of $\pi B_0 I(0)$ in the natural prime mean bound from approximately $0.775488$ to $0.768166$. The argument allows arbitrary overlap of the three sets of primes. The target $\zeta(2)+o(1)$ for this mean remains open.

Run `python3 verify_phases.py` for the [constants and finite Fourier checks](output/verification-phases.txt) and `python3 verify_square.py` for the [square class tests](output/verification-square.txt).

[Multiplicative orders and twisted moments](output/pdf/orders.pdf) gives five results about the weighted moment.

- **Theorem 4** gives the sharp mean $(2+o(1))\log p$ on every interval of consecutive twists of length at least $p^{1/4}(\log p)^{-3/4}\log\log p$ for most generators of the even character group modulo $p$. At a Wieferich prime for a fixed base the exponent $-3/4$ can be replaced by $-5/4$. The interval may start at the principal character. The theorem quantifies the loss from averaging and proves a converse. A sharp prime mean for any fixed interval length starting at the principal character would suffice for density zero.
- **Theorem 5** separates the original moment from an interval starting at the principal character. After averaging over the step, the remaining indices have mean $2\log p+\gamma-\log(8\pi)$ up to an error whose absolute value averages at most $Q^{-1/4+o(1)}$ over primes in $(Q/2,Q]$, uniformly in the interval length.
- Theorem 1 shows that reduced ratios with height at least $\exp((\log Q)^\beta)$ for fixed $\beta>13/18$ and order at most $Q^{2/3}(\log Q)^{0.09}$ contribute $o(\log Q)$ to the mean.
- Theorem 2 gives the sharp mean $(2+o(1))\log Q$ after averaging over additional twists modulo $p$. It holds uniformly over cosets and both parities when the even subgroup order $d$ dividing $p-1$ satisfies $d\le\sqrt Q\exp(- (\log Q)^b)$ for fixed $9/14<b<1$. The original family has $d=p-1$ and remains outside this range.
- Theorem 3 relates the variance across individual even twists to the moment at $\sigma=1$. A mean variance tending to zero would imply density zero for every fixed integer base.

Run `python3 verify_switch.py` for [exact checks](output/verification-switch.txt) of the order, projection, factor switching and sieve arguments. Run `python3 verify_twists.py` for [numerical checks](output/verification-twists.txt) of the theta transformations, character averages and variance identity on finite sums. Run `python3 verify_intervals.py` for [checks of short intervals](output/verification-intervals.txt), including the Fourier multipliers, the converse, the diagonal constant and the theta transformation modulo $p$.

[Small ratios and the Fermat quotient moment](output/pdf/packing.pdf) improves the proposed pointwise bound to $O(p^{1/4}(\log p)^{1/4})$. At Wieferich primes for a fixed base $a$ it becomes $O_a(p^{1/4}(\log p)^{-1/4})$. Each multiplicatively independent fixed rational in the kernel saves a further factor of $\sqrt{\log p}$ relative to the unrestricted bound. Theorem 1 gives a uniform estimate in terms of the number of reduced fractions of height at most $p^{0.001}$ in the kernel. Theorem 2 treats shifted moments.

Run `python3 verify_packing.py` for [finite checks](output/verification-packing.txt) of the fourth moment identity, packing and multiplicative energy inequalities. The tests use scaled examples at 89 primes.

[Weighted moments of Fermat quotient characters](output/pdf/moments.pdf) studies the second moment in Theorem 3 of the diagonal paper. Theorem 1 gives a formula on the critical line in terms of reduced fractions, with bounded absolute error. The resulting upper bound is $O(p^{1/4}\sqrt{\log p})$. The desired mean upper bound of $(2+o(1))\log Q$ and even a fixed multiple of $\log Q$ remain open.

- Theorem 2 extends the collision estimate to short intervals. If $\log T=(\log Q)^{b+o(1)}$ for fixed $0<b\le 1/2$, the mean collision count is at most $T^{2-(5+\sqrt{65})b/10+o(1)}$.
- Theorems 3 and 4 bound shifted moments. For $2/3\le \sigma<1$ a short sum over reduced fractions recovers the moment with mean absolute error tending to zero.
- Theorem 5 gives the proposed exponent $4286/2353=1.821504\ldots$ on $\log p$ for the least positive integer with nonzero Fermat quotient, using the additive energy estimate of [Shkredov, Solodkova and Vyugin](https://arxiv.org/abs/1302.3839v3).
- Theorem 6 gives an $O(\log\log p)$ bound at $\sigma=1$ and within a fixed multiple of $1/\log\log p$ to its left. The final sections give a cubic moment estimate and sufficient conditions using amplified sums.

Run `python3 verify_moments.py` with `verify_collision.py` in the same directory for the [finite checks](output/verification-moments.txt). These include tests of the Gaussian expansion and the sieve weights. The checks use exact fractions and floating-point arithmetic.

## The diagonal in Fermat quotient collisions

[The diagonal in Fermat quotient collisions](output/pdf/diagonal.pdf) studies H = floor(exp(log Q / L)) with L = log log Q. In bounds of the form H^(1 + (c + o(1)) log L / L), the proposed mean coefficient c decreases from 2/3 to 71/117 and the pointwise coefficient from 1 to 64/71. The mean is over primes in (Q/2, Q]. The proof groups prime powers by frequency and estimates the entropy gained by permuting them among independent products.

Theorem 2 gives three ranges of multiplicative orders contributing o(H) off the diagonal. Theorem 3 gives a sufficient weighted second moment estimate for a constant bound or the diagonal asymptotic. The needed moment bound remains open. Section 8 explains why the exponent bounds and product identity alone permit an unbounded normalized count.

Run `python3 verify_diagonal.py` alongside `verify_collision.py` with assertions enabled for the [finite checks](output/verification-diagonal.txt). The entropy and Gaussian integral checks use floating-point arithmetic.

## Collisions of Fermat quotients

[Collisions of Fermat quotients](output/pdf/collisions.pdf) improves the proposed mean exponent in Theorem 3 of the simultaneous ranges draft from 7/5 to (35 − √65)/20 = 1.346887… throughout the same range. The proof combines a count of reduced fractions with a large sieve for characters of order p modulo p². Theorem 3 gives the dependence on the length of the interval of bases.

For H equal to the integer part of exp(log Q / log log Q), the pointwise count is H^(1+o(1)). Section 4 gives an explicit rate, a bound on the number of exceptional primes, and a consequence for the least nonzero Fermat quotient. The collision estimate still permits a count of 3H at every prime. The diagonal asymptotic and fixed-base density zero remain open here.

Run `python3 verify_collision.py` with assertions enabled for the [finite checks](output/verification-collisions.txt). These check reduced products, exact Fourier coefficients, nearby frequencies, weighted convolutions, the separation of prime factors in the packing argument, and exponent identities.

## Simultaneous ranges of prime cutoffs

[Wieferich primes over simultaneous ranges](output/pdf/uniform.pdf) studies what the growing-base average can say about a fixed base. Theorem 1 gives one exceptional set of bases for a whole interval of cutoffs. For almost all integer bases with largest prime factor L, the proportion is bounded by a constant times L^(-1/25) simultaneously for L ≤ X ≤ exp(L^(1/4)). The upper endpoint is finite for each fixed base.

Theorem 2 constructs comparison maps that preserve the average and product identities with arbitrary prescribed behavior at 2. These maps do not satisfy the unrestricted congruences of real Fermat quotients. Section 4 gives two sufficient estimates for fixed-base density zero and a partial bound toward the second. Neither sufficient estimate has been proved.

Run `python3 verify_uniform.py` with assertions enabled for the [finite checks](output/verification-uniform.txt). The estimates for growing parameters still require independent mathematical review.

## Determinants for arbitrary fixed bases

The [height draft](output/pdf/height.pdf) treats every fixed integer base of absolute value greater than one and every prescribed reduced progression. Section 4 uses half the original grids and shorter windows. The leading coefficient of the height bound drops from 2 to 115/288. The comparison works at grid denominator 6 and falls short for every larger admissible denominator. Sections 5 and 6 give limitations on counting singular rows and on using many translated intervals simultaneously. [Details and the remaining gap](height/).

The [fixed-base research draft](output/pdf/fixed-bases.pdf) extends the harmonic identities and interpolation matrices to every integer base of absolute value greater than one. It gives a sufficient height estimate for positive lower density. At base 7 the cost bound of 7.598 exceeds the available gain of 49/9, so the density question remains open. The draft also gives a limitation on the number of harmonic values needed. See the [source and reproduction instructions](fixed-bases/) and [finite checks](fixed-bases/verification.txt).

## Larger bases

See the [base-5 and varying-base notes](BASE5.md) for the results, verification scripts and build instructions. The [base-5 draft](output/pdf/base5.pdf) gives the same bounds for 25, 125 and all signed positive powers of 5. The [average over larger bases](output/pdf/varying.pdf) tends to zero when the range of bases grows faster than every fixed power of log(X). This leaves individual bases such as 7 and 11 open.

## New base-2 results

[Reflected classes in unequal Bachmann determinants](output/pdf/reflected.pdf) gives proposed upper bounds of **0.6632319065888** for upper relative density and **0.5254172012486** for the weighted upper density. Ogarko v2 gives 0.663232425 and 0.5254173511 respectively. The new argument counts additional null vectors and extends the second division to unequal sets of offsets. Section 4 constructs a model set of primes with upper relative density greater than 0.6632319065652 satisfying the eight new numerical inequalities at all scales.

Run `python3 verify_reflected.py`, `python3 verify_reflected.py --short` and `python3 reflected_barrier.py` for the [exact checks](output/verification-reflected.txt). The second command gives the alternative bound 0.6632319302809 without the second section of the new note.

For the earlier work, start with the [collected proofs](output/pdf/base2-collection.pdf). The first four notes contain the new arguments and the last two supply the earlier results used in the first note.

- [Nonsymmetric determinants](output/pdf/extension.pdf) improves the proposed upper bound from 0.663232301768 to 0.6632321441158. The corresponding logarithmically weighted upper bound is 0.5254173108553. An additional contribution at the prime two and estimates at odd primes allow unequal cutoffs for all eight profiles.
- [Limits of the inequalities](output/pdf/barrier.pdf) gives a model set with upper relative density exceeding 0.663232144102 that satisfies all eight numerical inequalities at every scale. A second set exceeds 0.66313 with the integral costs throughout the parameter ranges of Theorem 1. These sets show why combining those estimates alone cannot prove density zero. They give no lower bound on the density of Wieferich primes.
- [Exact product and rank tests](output/pdf/product.pdf) evaluates determinants of one parity. Section 7 gives an exact congruence for certain mixed minors with unequal row and column sets. Section 8 shows where the rank bound for the new matrices is sharp.
- [Changes of row and column sets](output/pdf/partitions.pdf) gives a general estimate at the prime two and a formula for optimizing the distribution of single indices at any one prime.

The larger family of all possible nonsymmetric determinants is outside the scope of the obstruction. No optimality claim is made for that family.

## Earlier estimates

The base-2 bounds use [Vitaliy Ogarko, More than one third of primes are non-Wieferich, v2](https://arxiv.org/abs/2612.36233v2). The short argument uses eight cutoff choices and 50 scales. The supplement gives a separate proof of the improved cost at the first cutoff, using unequal row and column sets. Its local argument relies in particular on Ogarko's Lemmas 6.5 and 6.6. The supplementary estimate gives an upper bound of 0.525417350881 for the logarithmically weighted upper density. The model set in the two notes explains why even the improved numerical inequalities alone allow a positive density.

The base-3 argument uses Koide’s interval and residue classes with cutoffs in the ratio 3 to 2 for the common and remaining indices. For each of the three bases, the bounds also hold for its signed positive powers.

## Finite prime survey

Two independent searches through $2^{31}$ agree on the counts of odd Wieferich primes. There are **2 in base 2, 2 in base 3 and 4 in base 5** among the 105,097,565 primes through that cutoff. The [survey](survey/README.md) includes counts on successive intervals, source code and checks. A finite cutoff gives no upper bound on the limiting density.

## Checking the calculations

Run these commands in the directory containing this file with Python 3.9 or later and assertions enabled. Only the standard library is used.

```
python3 verify_extension.py
python3 verify_barrier.py
python3 verify_product.py
python3 verify_mixed.py
python3 verify_partitions.py
python3 verify_balance.py
python3 certificate.py
python3 verify_costs.py
python3 verify_unequal.py
python3 certificate3.py
python3 verify_base3.py
```

The first six commands check the nonsymmetric determinant arguments. The two numerical certificates use exact rational bounds and the scales from `certificate.py`. The remaining four programs compare the structural formulas with direct finite calculations. These include the primes 1093 and 3511. See the [new verification log](output/verification-nonsymmetric.txt).

For the final five commands the following details apply.

- The first two programs verify the combination of 50 terms and all eight cost bounds. The second integrates over several million intervals and may take a minute.
- The third verifies the two additional integrals and the improved combination in the supplement. It uses the first program's table.
- The fourth verifies the exact piecewise integrals and the combination of 16 scales for base 3.
- The last checks the local base-3 calculations on 154 large-prime cases with 188,507 retained entries and 145 small-prime cases modulo prime cubes. These checks are finite consistency tests.

The [verification log](output/verification.txt) contains the results. The scripts assume the analytic estimates in the drafts and their cited sources.

## Rebuilding the PDFs

Each note is self-contained as a TeX source. The collection includes previously built PDFs. Use a TeX distribution with the Palatino and Courier fonts and the pdfpages package.

```
mkdir -p output/pdf
for note in base2 unequal base3 base5 varying uniform collisions diagonal moments packing orders phases reflected extension barrier product partitions
do
    latexmk -pdf -outdir=output/pdf "$note.tex"
done
latexmk -pdf -jobname=base2-collection -outdir=output/pdf collection.tex
```

The earlier combined base-2 PDF places the short note before the supplement. The two parts have independent pagination and references.
