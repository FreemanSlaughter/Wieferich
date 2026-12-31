# Wieferich primes in base 5 and averages over bases

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

These are research drafts for verification. The proposed bounds need independent mathematical review. The scripts test calculations and finite cases. They do not certify the complete proof or establish priority.

## Results

[Ogarko’s Theorem 1.1](https://doi.org/10.5281/zenodo.25727924) gives a lower density above 2.05% for base-5 non-Wieferich primes. The proposed lower bound of **2.87935%** counts only primes congruent to ±1 modulo 5 in the numerator, with all primes in the denominator.

- [Base 5](output/pdf/base5.pdf) gives a proposed upper relative density below **0.9712065** for base-5 Wieferich primes. The upper bound with weights log(p)/p is **0.9509125**. Both bounds hold for every fixed base of the form ±5^k with k a positive integer. Section 5 explains the role of the three polynomial blocks. Section 6 combines the divisibility estimates and the 16 scales.
- [Averages over bases](output/pdf/varying.pdf) bounds the mean proportion of Wieferich primes up to X over integer bases from 5 through H. It tends to zero if log(H)/log(log(X)) tends to infinity. For H = (log(2X))^3 the upper limit is below 0.34352 using Ogarko's Theorem 1.1. A separate estimate bounds the upper limit of the mean over bases 5, 10 and 20 by 7/9.

The second note does not give an individual upper bound for 7, 10 or 11. Neither note proves relative density zero for any fixed base.

## Complementary progressions

The [height and progressions draft](output/pdf/height.pdf) applies the reflection estimates above to primes congruent to ±2 modulo 5 by changing the upper window to two fifths. Adding the disjoint pairs gives proposed lower bounds of **5.7587%** natural and **9.8175%** weighted for non-Wieferich primes. The corresponding upper bounds for Wieferich primes are 0.942413 and 0.901825. See [the transfer proof](height/five.tex) and [verification instructions](height/).

## Checking the base-5 calculations

Run these commands from the directory containing this file with Python 3.9 or later and assertions enabled. No external packages are needed.

~~~sh
python3 verify_rank5.py
python3 verify_reflection5.py
python3 verify_large5.py
python3 verify_determinants5.py
python3 certificate5.py
~~~

- The rank check encloses the Fourier determinant by exact rational intervals.
- The reflection check treats 860 cases, the local tables and the integrals with a bound for the remaining tail.
- The large-prime check treats 124 primes, including 20771 and 40487. It compares the shift identities, poles and proportional rows against direct computations.
- The determinant check constructs seven rational matrices from the defining sums and tests the local bounds for 475 pairs of a matrix size and a prime. It also checks the signed recurrence in Section 3.
- The numerical certificate verifies the final cost, the logarithmic weight and the integral of the clipped sum of 16 dilates.

See the [verification log](output/verification5.txt). The bounds use exact comparisons throughout. Some display values in the log are rounded.

## Building the notes

The TeX sources are self-contained. Use a TeX distribution with latexmk, the Palatino and Courier fonts, and the standard AMS packages.

~~~sh
mkdir -p output/pdf
latexmk -pdf -outdir=output/pdf base5.tex
latexmk -pdf -outdir=output/pdf varying.tex
~~~
