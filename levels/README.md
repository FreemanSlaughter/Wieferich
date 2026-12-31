# Smith levels and sparse harmonic grids

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](../output/pdf/levels.pdf) · [Verification log](verification.txt) · [Previous comparison](../compensation/)

The gap in the signed base-seven comparison falls from **0.5324719252 to 0.5298763662**. The new estimates do not prove positive lower density at seven or in arbitrary prescribed progressions. The proofs await independent review.

## Base seven

All entries below are in units of the squared matrix size for log valuations. The gain column counts each positive exponent once at a Wieferich prime and shows the total available if all primes are Wieferich.

| Source | Cost bound | Available gain |
| --- | ---: | ---: |
| Prime 7 | 0.567557 | 0 |
| Other primes up to the matrix size | 0.899533 | 0.084314 |
| Above the matrix size | 1.267923 | 2.120823 |
| **Total** | **2.735013** | **2.205137** |

* The [interpolation lemma](lattice.tex) counts vector polynomials with local conditions on intervals. The [small-prime calculation](obstruction.tex) gives the first Smith count down to $m/13$. The [large-prime calculation](jets.tex) determines both counts up to bounded error for $p>m$ at Wieferich primes. The correction of $13/1080$ in the last row applies equally to cost and gain.
* The [additional pairing](pair.tex) uses both complete triples at a repeated residue. This increases the average gain by $245/94392$ and accounts for the improvement in the signed gap.
* At [seven itself](seven.tex), the negative cost is sharp to leading order. The [moment argument](mesh.tex) gives an exact determinant valuation when $m=2n$ and $4v_7(n)>3\lfloor\log_7(m-1)\rfloor$. Such orders lie within $O(R^{3/4})$ below every large scale $R$. All exponents there are strictly negative.
* The [next-level argument](higher.tex) bounds how many exponents can be at least two in part of the large-prime range. At the genuine base-seven Wieferich prime $491531$, with $m=140000$ and $s=5$, at least **104881** exponents are exactly one. The proof does not bound the size of the remaining positive exponents.

The [signed comparison](balance.tex) quantifies a limitation. Keeping the cost at seven and the ordinary size estimate fixed, even optimistic improvements to the first two counts on fixed ranges leave a gap above **0.35987**. This statement concerns this particular comparison. Further positive powers, other matrix sizes, or a different determinant may change it.

## Prescribed progressions

The [sparse construction](sparse.tex) expresses the harmonic identity using at most $\varphi(D)/2+\omega(D)$ even grids for $D\ge8$. Missing labels and simultaneous omissions reduce the leading height coefficient from $51/128$ to $2015/6912$ as $D$ grows. The gain $577/756$ is preserved.

For [one class modulo fourteen](class.tex) the bound for the displaced three-grid height is $7572989/2280960+(7/24)\log 7$, about **3.887646**. The numerator threshold is $385/216$ and the signed threshold is $21553/10800$. These use a different matrix from the undisplaced comparison. The two endpoints give different fractional parts, so the second endpoint's intervals must be translated before taking the union modulo $p$.

## Reproduction

Run from this directory in the repository, with Python 3.10 or later and a TeX installation containing latexmk and the Palatino packages.

```sh
./verify.sh
latexmk -pdf -halt-on-error -interaction=nonstopmode levels.tex
```

The Python scripts use the standard library. The verification driver also runs earlier checks from the sibling [compensation](../compensation/) directory, which report the earlier constants at the end of the log. The updated comparison appears under `check_balance.py`, which calls `check_jets.py`. Run with assertions enabled.

The rational interval, rank, and integration certificates verify finite steps used in the proofs. The small matrix examples with adjusted regular terms test the model Wieferich condition. They do not identify new Wieferich primes. The unadjusted large-prime example uses a modular powering check and the proved interpolation bounds, without constructing a matrix of order 140000.
