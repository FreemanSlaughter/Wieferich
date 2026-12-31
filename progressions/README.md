# Non-Wieferich primes in progressions

[Research draft](../output/pdf/progressions.pdf) · [Verification log](verification.txt)

The proposed bounds are for base 2 and all its signed positive powers. Each denominator in the table uses only the primes in the indicated class or pair. The paper also gives the bounds with all primes in the denominator. All entries are lower bounds on lower densities, in percent.

| Primes counted | Natural | Weighted by log(p)/p |
| --- | ---: | ---: |
| Each individual class 1, 5, 7, 11 modulo 12 | 1.466 | 2.328 |
| Each pair {1, 11} or {5, 7} modulo 12 | 13.526 | 22.924 |
| Each individual class 1, 3 modulo 4 | 5.286 | 8.826 |

The first row also yields at least 1.466% natural lower density within each reduced class modulo 3 or 6 by addition. The rows overlap. Their bounds should not be added across rows.

The proof uses the interpolation and rank ideas in the [fixed-base draft](../fixed-bases/). The directed sum in Section 2 uses signed nodes and one polynomial variable of degree one in the node. In Section 3, moving both endpoints in opposite directions distinguishes the two signs. Section 4 uses a different symmetric matrix for modulo 4.

## Other bases and progressions

Section 5 constructs a separate matrix for any fixed integer base of absolute value greater than one and any prescribed reduced progression. Its rank drops at Wieferich primes in a specified interval and a subprogression. Proving positive lower density in general would require a sharper estimate than the draft obtains.

## Verification

From this directory use Python 3.9 or later, standard library, assertions enabled.

```sh
python3 verify_signed.py
python3 verify_single.py
python3 verify_moving.py
python3 verify_general.py
latexmk -pdf -outdir=build progressions.tex
```

The scripts check the finite rank examples, valuations, window and pole formulas, integrations and scale overlaps. The cases at 1093 and 3511 test the formulas at actual Wieferich primes. These checks do not establish the asymptotic results. The proofs await independent review.
