# Heights and arithmetic progressions for non-Wieferich primes

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](../output/pdf/height.pdf) · [Verification log](verification.txt)

The proofs await independent mathematical review. Positive lower density for every fixed integer base in every reduced arithmetic progression remains open here.

## Proposed lower bounds

The percentages in each row use only the primes in the indicated set as denominator. The weighted bounds use log(p)/p. The same results hold for fixed signed positive powers of the indicated base.

| Base | Prime set | Natural | Weighted |
| --- | --- | ---: | ---: |
| 3 | Each individual class 1, 5 modulo 6 | 4.782% | 7.456% |
| 5 | Each pair {1, 4} or {2, 3} modulo 5 | 5.7587% | 9.8175% |
| 5 | All primes | 5.7587% | 9.8175% |

[Section 1](three.tex) uses the two endpoint translations −m/3 and m/4. [Section 2](five.tex) replaces one fifth by two fifths in the [base-five construction](../base5.tex) and permutes the residue labels. It uses the [symmetric rank criterion](../fixed-bases/rank.tex) and the original reflection estimates. The new result counts the pair {2, 3} together. It does not separate the signs.

## The remaining general problem

[Section 3](local.tex) tightens the height bound for the [earlier prescribed-progression determinant](../progressions/general.tex). [Section 4](fold.tex) changes that determinant. Reflection allows us to keep just the even grids. A change to the harmonic identity handles even bases when the denominator is divisible by four but not eight. Counting distinct marked residues saves a further term on both signs of the target class.

For base $a$ and progression modulus $d$ the grid denominator is $D=\operatorname{lcm}(d,2\operatorname{rad}(|a|))$, with 4 replaced by 8. Write $H$ for the limsup of the logarithm of the absolute reduced numerator of a nonzero maximal minor divided by $m^2$. The bound and sufficient condition in Theorem 3 are

$$
H\le \frac{115D}{288}-\frac{53D}{288\varphi(D)}+C_{D/2},
\qquad
H<\frac{2401D}{3168\varphi(D)}\quad\text{would suffice.}
$$

The term $C_{D/2}$ in Section 4 comes from the prime divisors of the grid step. The comparisons below use the same units and round to four decimals.

| Example | D | Height upper bound | Sufficient threshold |
| --- | ---: | ---: | ---: |
| Base 3, either reduced class modulo 6 | 6 | 2.2557 | 2.2737 |
| Base 7, any reduced class modulo 14 | 14 | 5.7284 | 1.7684 |

The estimate falls short for every admissible $D\ge 8$. Even with the shorter windows, clearing all negative Smith exponents incurs a cost proportional to $D$ for prime bases with $D$ twice the base. This leaves open the possibility of cancellation by positive exponents.

[Section 5](marking.tex) bounds the cost of counting singular rows without other savings as the denominator grows. [Section 6](amplification.tex) gives a rank obstruction for a class of arguments using many translated intervals and formal harmonic identities.

## Reproduction

From this directory with Python 3.9 or later and assertions enabled, run

~~~sh
sh verify.sh
latexmk -pdf -halt-on-error -outdir=build height.tex
~~~

The checks use the Python standard library and include two existing certificates in the parent directory. The finite checks test identities, local ranks, profile areas and numerical inequalities. The asymptotic deductions require the mathematical arguments in the drafts.
