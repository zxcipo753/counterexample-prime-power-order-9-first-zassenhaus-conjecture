# Rational Conjugacy in Integral Group Rings at Each Finite Order

Qian Peng and Peiwei Wu · December 29, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Prior v1.1.2 baseline](https://doi.org/10.5281/zenodo.25776114) · [All published versions](https://doi.org/10.5281/zenodo.25752312)

This `v2.0.0` release expands *Rational Conjugacy at Prime-Power Orders in Integral Group Rings* (v1.1.2) to all finite orders. The initial title was *A Prime-Power Counterexample of Order 9 to the First Zassenhaus Conjecture*. The concept DOI in the citation metadata identifies the series.

## Results

For each integer $m>1$, every normalized unit of exact order $m$ in the integral group ring of every finite group is rationally conjugate to a group element precisely when $m$ is prime. Among finite solvable counterexamples the minimum Fitting height is three at composite prime powers and two at other composite orders.

| Result | Construction | Location |
| --- | --- | --- |
| Theorems 1–2 | The prime-order argument and two classes with a common $p$th power in special linear groups | Sections 2–6, 10–11 and Appendix A |
| Propositions 7.1–7.2 | The three-class example in $\mathrm{SL}_{10}(\mathbb F_{1009})$ | Section 7 |
| Theorems 3–4 | Solvable groups of height three, including an order-four unit in a group of order $2^{20}3^5$ | Sections 8–11 |
| Theorem 5 | Any integral list of sum one at each order with two distinct prime divisors | Section 12 |
| Theorem 6 | Prescribed negative entries in large alternating and linear groups, and an application to the natural matrix of a unit | Section 13 |
| Theorem 7 | Independently prescribed multiples of $p^s$ in the discrepancies at intermediate powers, for odd $p$ | Section 14 |

The finite groups and the classes can depend on the coefficients. For Theorem 6 the general list at a power of two is required to have exactly one odd entry. No necessity is asserted. The case of two coefficients $1+b,-b$ works at every composite order. In Theorem 7 a unit of order $p^3$ can have a single nonzero partial augmentation even though its $p$th power has a negative one. The formula for the power leaving order $p$ in the [prime-order paper](https://doi.org/10.5281/zenodo.25758669) still holds.

## Formal proof coverage

The accompanying archive [PrimePower-lean4-e2e-v112.tar.gz](PrimePower-lean4-e2e-v112.tar.gz) is the unmodified Lean 4 package from the published v1.1.2 baseline ([Zenodo 25776114](https://doi.org/10.5281/zenodo.25776114)). It proves the twelve statements retained here as Theorems 1–3, Lemmas 2.1, 5.1, 6.1, 10.1 and Propositions 2.2, 3.1, 7.1, 7.2, 10.2. These statements are unchanged. The archive records 220 Lean 4 modules, 1,401 roots and 66,178 declarations in the kernel replay. It includes 71 modules from the prime-order proof with relocated imports.

In both solvable families for Theorem 3 the formal construction uses an index field of characteristic two and a matching pair of rank $p^3$. It proves the same existence results, including height three and, in the second family, exactly the prime divisors $2,p$ and an entry $-b$. Its auxiliary sizes need not agree with the constructions in Sections 8 and 9.

The full Main Theorem and Theorems 4–7 have proofs on paper. The existing formalization covers twelve of the sixteen numbered statements. It does not certify the expanded manuscript as a whole, the new parameter choices, the matrix application or the Python runs. For the statement map and the two recorded kernel replays consult _SCOPE.md_ and _verification.json_ in the archive. Its file hashes and distribution checks apply only to the published files at the version DOI above.

## Reproduction

The source uses a standard LaTeX installation with the packages listed in the preamble. The title-page date is December 29, 2026. The manifest covers the six files distributed with it. To check the sources, run the finite tests and build the manuscript on a machine with Tectonic installed, use

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
SOURCE_DATE_EPOCH=0 tectonic -Z deterministic-mode main.tex
~~~

The verifier uses the Python standard library. Keep the source beside it for the transcription check of the order-four table.

- At order nine the recurrence and polynomial transforms cover 24,310 multisets and 218,790 signed counts. These counts enter the worked example. The verifier also checks the rank-nine pair and 48 affine traces.
- At order four the verifier enumerates 16,384 words, compares two methods on 120 multisets, and checks the 30 canonical rows against the source. It also checks the rank-76 action, products and traces. Section 3 gives a direct proof of the two inequalities.
- The verifier tests the long cyclic pair at $3,5,7,11$, the short pair and both scalar choices at $3,5,7$, one free orbit at $2,3,5$, and an example of approximation in a rational matrix algebra. At three it checks the 8,192 elements of the middle group against generators and the 70 full blocks on a 640-dimensional multiplicity space, with 64 required.

Section 15 separates these tests from the general proofs. Neither finite table is required for the Main Theorem. The script does not construct global unit coefficients, check every simple module, or implement the new families. Appendix B specifies a finite construction for Theorem 2 without a complexity bound.

## Correspondence

[Qian Peng](mailto:qianpeng@student.unimelb.edu.au) is the corresponding author.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
