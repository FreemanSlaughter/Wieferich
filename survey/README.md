# Finite survey of Wieferich primes

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For each base $a=2,3,5$ the search counts odd primes $p$ coprime to $a$ for which
$a^{p-1} \equiv 1 \pmod{p^2}$. At each power of two $X$, the columns ending in
`_interval` count primes in $(X/2,X]$. The other counts are cumulative through
$X$. The denominator $\pi(X)$ counts all primes, including 2. The final three
lines list the corresponding Wieferich primes.

The [full table](prime_survey.txt) covers 105,097,565 primes through $2^{31}$. Two implementations agree on all eight base and prime pairs. See the [independent output](rechecked.txt) and [verification log](verification-survey.txt).

| Base | Odd Wieferich primes through $2^{31}$ |
| --- | --- |
| 2 | 1,093 and 3,511 |
| 3 | 11 and 1,006,003 |
| 5 | 20,771, 40,487, 53,471,161 and 1,645,333,507 |

## Reproduction

Run the following commands from this directory.

The primary search uses standard C++17. Choose an exponent from 1 through 31.
For the full run use

```sh
c++ -O3 -std=c++17 prime_survey.cpp -o prime_survey
./prime_survey 31 > prime_survey.txt
python3 verify_prime_survey.py prime_survey.txt
```

A segmented sieve crosses off odd multiples from the square of each odd
prime through the square root of the limit. A composite candidate has a
prime factor in this range. For each surviving prime, binary powering
keeps a residue as $u+pv$ with $0\le u,v<p$. Squaring changes the digits to
$u^2\bmod p$ and $(2uv+\lfloor u^2/p\rfloor)\bmod p$. Multiplication by
$a$ changes them to $au\bmod p$ and $(av+\lfloor au/p\rfloor)\bmod p$.
With $p<2^{31}$ and $a\le 5$, the intermediate integers are all below $2^{63}$.
The final low digit must be one by Fermat's little theorem. The high digit
is the Fermat quotient modulo $p$.

The Python checker recomputes $\pi(X)$ at every cutoff by counting integers
according to their least prime factor on the set of floor quotients.
It verifies primality and the congruence for every listed hit and repeats
the exhaustive search up to $2^{20}$ using Python modular exponentiation.

An independent full-range check uses an unsegmented sieve, right-to-left
binary powering and 128-bit multiplication modulo $p^2$. This optional
implementation requires a compiler with unsigned 128-bit integers. With
GCC and OpenMP, run

```sh
g++ -O3 -std=c++17 -fopenmp recheck_survey.cpp -o recheck_survey
OMP_NUM_THREADS=3 ./recheck_survey > rechecked.txt
python3 verify_prime_survey.py prime_survey.txt rechecked.txt
```

## Interpretation

A finite survey cannot settle an asymptotic density. Changing membership
above the last tested prime preserves every table entry and can change the
limiting proportion. The survey tests only three fixed bases. It cannot
control the contribution of all reduced fractions in the moment expansion.
