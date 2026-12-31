# Fixed-base Wieferich determinants

Research draft extending [Freeman Slaughter's Wieferich project](https://github.com/FreemanSlaughter/Wieferich), especially Sections 1, 2, 5 and 6 of [base5.tex](https://github.com/FreemanSlaughter/Wieferich/blob/main/base5.tex).

**Status.** The draft gives two interpolation constructions for every fixed integer base of absolute value greater than one. It does not establish positive lower density of non-Wieferich primes in general, or zero density of Wieferich primes. The proofs require independent review.

## Reading guide

- Sections 1–2 give a sufficient height bound and rational weights by solving a second difference equation on a finite cycle. The three vanished entries avoid endpoints.
- Sections 3–5 give the characteristic-zero rank criterion, the reduction modulo primes, and a first height estimate. The rank proof replaces case-specific enclosures by the Gelfond–Schneider theorem.
- Section 6 keeps one endpoint at a sixth. It uses a second finite Fourier argument, including reduction in characteristic two. Two additional shift classes suffice to include arbitrary powers of 2 and 3. Proposition 5 treats primes in the range where some window denominators can be singular.
- Section 7 gives an exact cost comparison for bases 5 and 7. Its bound at 5 is weaker than Slaughter's. At 7 the cost bound 7.598 exceeds the available gain 49/9. Holding the small and large prime bounds fixed, it would suffice to reduce the intermediate-prime cost from 3.853 to 1.700. This is a sufficient target, not a lower bound for that cost.
- Section 8 gives an obstruction to using boundedly many harmonic values for all bases within the stated formal identities.

## Reproduction

Python 3.9 or later, standard library, assertions enabled. Run in this directory.

```sh
python3 verify_sixth.py
python3 verify_fixed.py
python3 verify_gain.py
python3 verify_cost.py
latexmk -pdf -outdir=build fixed.tex
```

The programs cover rational systems and harmonic sums, direct rational matrices and prescribed kernel vectors, marks and pole counts, selected determinant valuations, and the finite rank and area calculations for Section 7. Examples include base 20 at 281, base -104 at 313 and base 14 at 29. The examples were selected to exercise the proofs and do not estimate a density. See verification.txt for the output.

The Python checks do not verify the asymptotic arguments, theorems on characters and special functions, or priority.
