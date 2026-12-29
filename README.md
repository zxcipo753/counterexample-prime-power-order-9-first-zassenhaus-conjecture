# A Prime-Power Counterexample of Order 9 to the First Zassenhaus Conjecture

Qian Peng and Peiwei Wu · December 29, 2026  
[Paper](main.pdf) · [LaTeX source](main.tex) · [Verifier](verify.py) · [Repository](https://github.com/zxcipo753/counterexample-prime-power-order-9-first-zassenhaus-conjecture)

For $G=\mathrm{SL}_{10}(\mathbb F_{1009})$, Theorem 1 gives a normalized unit of exact order 9 in $\mathbb Z G$ with partial augmentations $1,-1,1$ on the three diagonal classes $a^G,c^G,b^G$ and zero elsewhere. The negative entry rules out rational conjugacy to any group element. The cube is rationally conjugate to $a^3=c^3=b^3$. Corollary 2 gives examples of every order $3^d$ for $d\ge 2$ by varying the group.

## Reproduction

Run the following commands from this directory. Check the supplied files before rebuilding, since compilation can change the PDF timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
tectonic main.tex
```

The verifier needs Python 3.8 or later and only the standard library. It checks the field and diagonal elements, the subgroup actions, the root graph and numerical bound, and the integral matrices and traces. It evaluates the weight inequalities of Proposition 3.1 by the recurrence in Section 3 and checks the results independently by polynomial multiplication.

The paper proves the representation-theoretic estimates, projective splitting and integral descent. Section 8.1 specifies a terminating search for one unit. The verifier does not perform that search or list the unit's coefficients.
