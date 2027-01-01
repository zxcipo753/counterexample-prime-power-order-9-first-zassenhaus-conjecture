# The First Zassenhaus Conjecture by Order of the Unit

Qian Peng and Peiwei Wu · December 29, 2026

[Manuscript](main.pdf) · [Source](main.tex) · [Finite checks](verify.py) · [Lean 4 proofs](#formal-proof-coverage) · [Zenodo series](https://doi.org/10.5281/zenodo.25752312)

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
| Theorem 8 | The exact criterion for the partial augmentation power property, with simultaneous failures in alternating and simple classical groups | Section 14 and Appendix A |

For a unit of order $m$, the power map on conjugacy classes always gives the row at exponent $j$ exactly when $\gcd(m,j)=1$ or $m/\gcd(m,j)$ is one or a prime. Thus the property holds universally at every power precisely for orders with at most two prime factors counted with multiplicity. At order eight the initial row can be supported on one class and the row of the square can have entries $5,-4$.

Section 6 gives two-class examples of order $p^2$ in every dimension $N\ge 2p+2$ for odd primes $p$ over prime fields of size $q\equiv1\pmod{p^2}$ with $q>4(1+(p-2)p^2)$. At higher powers, over suitable prime fields, Section 11 gives dimensions starting at $2p+3$ for odd $p$ and at eight for $p=2$.

The finite groups and the classes can depend on the coefficients. For Theorem 6 the general list at a power of two is required to have exactly one odd entry. No necessity is asserted. The case of two coefficients $1+b,-b$ works at every composite order. In Theorem 7 a unit of order $p^3$ can have a single nonzero partial augmentation even though its $p$th power has a negative one. The formula for the power leaving order $p$ in the [prime-order paper](https://doi.org/10.5281/zenodo.25778898) still holds.

## Formal proof coverage

The Lean 4 archive accompanying the [archived manuscript](https://doi.org/10.5281/zenodo.25752312) contains the sources and records of two clean checks. It proves the Main Theorem and all seventeen numbered results, whose statements are unchanged here. The Main Theorem includes the prime-order proof, the counterexamples and the lower bounds on Fitting height. The numbered results comprise eight theorems, four lemmas and five propositions.

- In both families of Theorem 3 the formal proof uses an index field of characteristic two and a matching pair of rank $p^3$. This changes the auxiliary sizes and preserves the stated height, orders and prime divisors.
- For Theorem 6 the paper and the formal proof group coefficients into three sums at prime powers and realize the grouping by permutation actions. The formal statement covers alternating, special linear and projective special linear groups.
- In Theorem 7 the formal proof enlarges the rank-$p^3$ matching pair using an integral cyclic permutation module. For $n=p^d$, each signed correction after induction contributes $np^3$ copies of $RGe$ in the formal proof and $n(2p-3)$ in Section 14 of the paper. The group and unit are chosen once for the entire signed array. The labels remain separated at every intermediate level, including levels with zero coefficients.
- For Theorem 8 the formal proof detects the total negative contribution of all mixed words. The paper separates one rotation class. Both give one witness in each target group for all excluded powers. The formal statements use concrete models of the classical groups.

The archive contains 359 project modules and 2,099 named theorem roots. The recorded checks cover 69,778 kernel declarations. See `SCOPE.md` for the statement comparisons and `verification.json` for the indices and digests. The additional dimension bounds, the extension of Theorem 6 to other classical groups, the application to Hertweck's question and the search procedures in Appendix B fall outside these formal claims. The five finite suites in `verify.py` are independent of the formal proofs.

## Reproduction

The source and finite verifier can be used together in this directory.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB -W error verify.py
SOURCE_DATE_EPOCH=0 tectonic --only-cached -Z deterministic-mode main.tex
~~~

The release checksums and source locations in the Lean archive refer to the original release files. For the following checks use an unmodified copy of [v2.0.2](https://github.com/zxcipo753/counterexample-prime-power-order-9-first-zassenhaus-conjecture/tree/v2.0.2) with the matching Lean archive in the same directory. The file digests do not apply to this revision.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
mkdir proof
tar -xzf PrimePower-lean4-*.tar.gz -C proof
(cd proof && shasum -a 256 -c SHA256SUMS && python3 -IB -W error check_scope.py --source .. && python3 -IB -W error proof_index.py)
~~~

The build command assumes a populated Tectonic cache. The Python checks inspect the archived evidence. Instructions for repeating the kernel checks are in the archive.

The verifier uses the Python standard library. Keep the source beside it for the transcription check of the order-four table.

- At order nine the recurrence and polynomial transforms cover 24,310 multisets and 218,790 signed counts. These counts enter the worked example and its use for lists at powers of three in Theorem 6. The verifier also checks the rank-nine pair and 48 affine traces.
- At order four the verifier enumerates 16,384 words, compares two methods on 120 multisets, and checks the 30 canonical rows against the source. It visits 139,128 nonzero plane weights and checks the rank-76 action, its fourth power, 144 group products, 36 graph traces and 144 induced comparisons. Section 3 gives a direct proof of the two inequalities.
- The verifier tests the long cyclic pair at $3,5,7,11$, the short pair and both scalar choices at $3,5,7$, one free orbit at $2,3,5$, and an example of approximation in a rational matrix algebra. At three it checks the 8,192 elements of the middle group against generators and the 70 full blocks on a 640-dimensional multiplicity space, with 64 required. The free-orbit tests give ranks 9, 28 and 126 against 8, 27 and 125 required full blocks, respectively. At three the other blocks of the 640-dimensional space have lengths 7, 1, 1 and 1.
- In the solvable order-four group the checks cover all 262,143 nonzero additive characters in 1,141 orbits. They verify the maximum fixed fraction $1/9$ and ranks $81,57,37,18,0$ on the multiplicity space.
- For the shorter lists the tests compute exact histograms for the two blocks at $3,5,7$ and all eight coordinates modulo nine. The three two-block minima at zero are $0,2/21,76/715$. The eight-coordinate lists have minimum signed mass $1/70$ at zero. The tests also count matchings for primes from five through 23.
- At order eight a separate calculation on 256 cosets tests the fusion of the two initial labels and the separation of the mixed pair. This tests permutations with formal coefficients only.

Section 15 separates these tests from the general proofs. Neither finite table is required for the Main Theorem. The script does not construct global unit coefficients, check every simple module, or certify the general parameter ranges. Appendix B specifies a finite construction for Theorem 2 without a complexity bound.

## Earlier releases

The manuscript archived as *Rational Conjugacy in Integral Group Rings at Each Finite Order* (v2.0.2) has the same mathematical text and statements as [v2.0.1](https://github.com/zxcipo753/counterexample-prime-power-order-9-first-zassenhaus-conjecture/tree/v2.0.1). The [previous Zenodo deposit](https://doi.org/10.5281/zenodo.25779043) contains v2.0.0.

The earlier titles were *A Prime-Power Counterexample of Order 9 to the First Zassenhaus Conjecture* and *Rational Conjugacy at Prime-Power Orders in Integral Group Rings*.

## Correspondence

[Qian Peng](mailto:qianpeng@student.unimelb.edu.au) is the corresponding author.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
