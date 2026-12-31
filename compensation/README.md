# Positive valuations in harmonic determinants

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](../output/pdf/compensation.pdf) · [Verification log](verification.txt)

The draft counts positive and negative Smith exponents in the same determinant. It leaves open positive lower density of non-Wieferich primes at base seven and the general result for prescribed arithmetic progressions. The proofs await independent review.

## An exact cancellation at seven

The [three-grid construction](large.tex) has indices 2, 10 and 8 modulo 14, with weights −4, −2 and 6. The [exact count](exact.tex) applies at base-7 Wieferich primes in the target pair when $7m/2+28<p<7m-28$. It determines how many exponents contribute at each of the first two Smith levels of the scaled matrix.

For $p=491531$, $m=140000$ and $s=5$ the counts for the original matrix are

| Negative | Zero | Positive, including infinite |
| ---: | ---: | ---: |
| 34,890 | 219 | 104,891 |

Every nonzero minor of codimension $e$ therefore has valuation at least $70001-e$. The count follows from the argument and interval arithmetic. It requires no full-rank assumption. The example shows why clearing denominators alone can overstate the cost.

## What remains for density

[Section 2](middle.tex) handles repeated residues below the matrix size. A derivative identity cancels the pole terms in the pairing of left and right kernel vectors. [Section 3](balance.tex) gives the combined comparison, in units of $m^2$ for log valuations.

| Contribution | Cost bound | Gain if almost all primes are Wieferich |
| --- | ---: | ---: |
| Prime 7 | 0.567557 | 0 |
| Remaining primes up to $m$ | 0.899533 | 0.081718 |
| Above $m$ | 1.279960 | 2.132860 |
| Total | 2.747050 | 2.214578 |

The remaining difference is **0.532472**. The correction from positive exponents can offset a negative valuation at the same prime. The gain column therefore belongs to a signed valuation inequality. The exact count above also limits further improvements from counting positive exponents once each in that range. Exponents greater than one could supply additional powers.

## A single reduced progression

[Section 4](progressions.tex) changes the two translations of the [folded construction](../height/fold.tex) to $-5m/12$ and $5m/24$. A common lift handles grid points that share a pole. The argument below the matrix size gives a further saving on both signs of the target class without a Wieferich condition.

For $D\ge8$ the reduced numerator height bound and sufficient threshold are

$$
H^*\le \frac{51D}{128}-S_D\frac{D}{\varphi(D)}+C_{D/2},\qquad
S_D\ge\frac{22073}{114240},\qquad
H^*<\frac{577D}{756\varphi(D)}\quad\text{would suffice}.
$$

At base 7 for each reduced class modulo 14, the upper bound improves from 5.7284 to 5.6379 using the specific value of $S_{14}$. The threshold rises from 1.7684 to 1.7809. This comparison uses a different determinant from the one for unrestricted base seven.

## Reproduction

Run from this directory with Python 3.9 or later and assertions enabled.

~~~sh
sh verify.sh
latexmk -pdf -halt-on-error -outdir=build compensation.tex
~~~

The scripts use the Python standard library. [check_exact.py](check_exact.py) verifies primality, the actual Wieferich congruence and the geometry of the numerical instance. Its small matrices and the local rank simulations in the other scripts adjust a regular term to impose the vanishing harmonic constant. Those simulations test local algebra. They do not classify the simulated primes as Wieferich. [check_determinants.py](check_determinants.py) separately computes unmodified rational determinants at six small sizes. The finite calculations cannot establish the asymptotic conclusions.
