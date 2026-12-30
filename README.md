# Rational Conjugacy at Prime-Power Orders in Integral Group Rings

Qian Peng and Peiwei Wu · December 29, 2026 · v1.1.2

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Zenodo (all versions)](https://doi.org/10.5281/zenodo.25752312) · [Repository](https://github.com/zxcipo753/counterexample-prime-power-order-9-first-zassenhaus-conjecture)

The title of v1.0.0 was *A Prime-Power Counterexample of Order 9 to the First Zassenhaus Conjecture*. The worked example and both of its weight calculations remain in Section 7. The paper treats every prime-power order and gives a separate construction for solvable groups.

## Results

Fix a prime $p$ and $d\ge 1$. The assertion that every normalized integral unit of exact order $p^d$ is rationally conjugate to a group element for every finite group holds exactly when $d=1$. For every $p$ and every $d\ge2$ the group can be chosen special linear, allowing it to vary with the order.

| Case | Construction | Where to read |
| --- | --- | --- |
| Prime order | Separation of individual diagonal subgroups and transfer to invariants | Appendix A |
| Order four | $\mathrm{SL}_7(\mathbb F_{373})$, two classes with the same square, a rank-76 integral action | Sections 3, 5 and 6 |
| Odd prime squares | $\mathrm{SL}_{64p^5}(\mathbb F_q)$, a uniform weight estimate and matching cyclic lattices | Sections 3, 4 and 6 |
| Order nine in ten dimensions | $\mathrm{SL}_{10}(\mathbb F_{1009})$, three diagonal classes with a common cube and coefficients $1,-1,1$ | Section 7 |
| Solvable groups | Fitting height three for every odd $p^d$ with $d\ge2$. The two-prime variant admits a prescribed negative entry $-b$ | Sections 8, 9 and 11 |

In the two-class constructions, the row at power $j$ is $2[a^j]-[c^j]$. The $p$th power of the unit is rationally conjugate to the common $p$th power of the two elements. Section 2 gives the local criteria. Sections 10 and 11 construct a principal integral lattice and recover the units. The final block embedding in Section 11 preserves the distinction of the two classes at higher orders.

Height three is sharp for solvable prime-power counterexamples by [Dokuchaev and Juriaans, Theorem 2.9](https://doi.org/10.4153/CJM-1996-061-7). **Order four in solvable groups remains open.** The classification for general composite orders is also open.

## Lean 4 formalization

The companion archive `PrimePower-lean4-e2e-v112.tar.gz` contains proofs of **all 12 numbered results** in 220 modules with 1,401 named theorems. The proof of Theorem 1 includes 71 modules of the [prime-order argument](https://doi.org/10.5281/zenodo.25758669) with their imports relocated. The proof of Theorem 2 constructs both special linear families and establishes the prescribed row for every integer power and rational conjugacy at the $p$th power. Proposition 7.1 gives the separate ten-dimensional example of order nine.

For both solvable families of Theorem 3 the Lean proof uses an index field of characteristic two and a matching pair of rank $p^3$. It establishes the existence statements with these different auxiliary choices, including Fitting height three and the exact prime divisors $2,p$ in the second family. The finite computations in Section 12 use the paper's parameters. They are independent of the Lean proofs.

Place the archive alongside the five files listed in `SHA256SUMS.txt` and the manifest itself. The archive expands directly into the directory you create. From the manuscript directory run

~~~sh
set -e
mkdir PrimePower
tar -xzf PrimePower-lean4-e2e-v112.tar.gz -C PrimePower
(
  cd PrimePower
  python3 -I -B -W error check_scope.py ..
  python3 -I -B -W error proof_index.py
  raw=$(mktemp)
  trap 'rm -f "$raw"' EXIT
  python3 -I -B -c 'import lzma, shutil, sys
with lzma.open("Ninth.ndjson.xz") as stream:
    shutil.copyfileobj(stream, sys.stdout.buffer)' > "$raw"
  python3 -I -B -W error audit.py "$raw" logs
  python3 -I -B -W error audit.py "$raw" recheck
)
~~~

See `PrimePower/SCOPE.md` for the statement map and `PrimePower/README.md` for the two recorded kernel runs and instructions for a fresh replay. The Python commands check archived evidence. They do not run the Lean kernel.

## Reproduction

Verify the distribution before rebuilding. The five entries in `SHA256SUMS.txt` cover the manuscript source and PDF, verifier, README and citation file. Repository metadata in `.zenodo.json` is excluded from that manifest. The scope checker verifies it separately when present. For a reproducible PDF, fix the build timestamp at the Unix epoch. The date printed on the title page is December 29, 2026.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
SOURCE_DATE_EPOCH=0 tectonic -Z deterministic-mode main.tex
~~~

The script uses Python 3.8 or later with the standard library. All checks remain active with `-O`. All four suites run by default. Keep the source beside the script to include the direct transcription check of the order-four table.

- **Order nine.** The recurrence and independent polynomial transforms cover 24,310 multisets and 218,790 signed counts. The script also checks the subgroup and root calculations, the rank-nine pair, and the 48 affine traces.
- **Order four.** The verifier enumerates 16,384 words, checks a second recurrence on 120 multisets and compares all 30 canonical rows with the source. It checks the rank-76 action, group products and traces.
- **Odd squares.** The long cyclic pair is checked by summands at $3,5,7,11$, with the full tensor action at $3$. The script tests the scaled bound, three sample fields and a small swap calculation. The free-orbit test uses one complement character at $2,3,5$. The approximation example uses a four-dimensional rational matrix algebra.
- **Solvable groups.** The short pair, affine counts for both scalar groups and $e^2=e$ for $e=(1-r_-)/2$ are checked at $3,5,7$. At $3$ the program tests all 8,192 middle-group elements against generators, builds the rank-27 correction and finds 70 full blocks on a 640-dimensional multiplicity space, with 64 required.

Section 12 distinguishes these finite checks from the algebraic proofs. The script does not establish the general estimates, perform projective splitting on all simple modules, implement global descent in the full group algebra or compute the unit coefficients. Appendix B specifies finite choices and a terminating search.

[Qian Peng](https://orcid.org/0009-0009-2486-2485) is the [corresponding author](mailto:qianpeng@student.unimelb.edu.au). [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) is the second author.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
