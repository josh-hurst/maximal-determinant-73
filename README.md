# Bounds for the maximal determinant of order 73

**[Read the preprint](bounds73.pdf)** · [LaTeX source](bounds73.tex) · [Matrix](M73.txt) · [Verifier](verify_matrix.py)

Project directed by [Josh Hurst](https://github.com/josh-hurst) · Version 1 · 25 December 2026

How large can the determinant of a 73 × 73 matrix be if every entry is either +1 or −1? Let $D(73)$ be the maximum absolute value. We obtain

$$
182 \le \frac{D(73)}{18^{35} 2^{72}} < 211.
$$

The exact maximum remains open. The two bounds have independent proofs.

* **Lower bound.** The matrix attains the ceiling for [Orrick and Solomon’s construction](https://arxiv.org/abs/math/0311292). In these units [Jasdeep Ahluwalia’s example](https://github.com/daniel-munro/leaps-in-bounds/pull/541) gives 178. The [original Gist](https://gist.github.com/josh-hurst/aa73085be44934d94455d01061126627) and [Leaps in Bounds certificate](https://github.com/daniel-munro/leaps-in-bounds/pull/771) cover the example alone.
* **Upper bound.** Barba’s classical bound gives about 216.75 in the same units. We use constraints on the inner products of both rows and columns to exclude values at or above 211 for every sign matrix of order 73. The normalized value need not be an integer.

## Check the example

Run `python3 -B verify_matrix.py` with standard Python 3.10 or newer and assertions enabled. The script reads [M73.txt](M73.txt), a row per line with + and − encoded as ASCII signs. It computes the absolute determinant by fraction-free elimination, recovers the order-72 input, and checks orthogonality and row sums. It should print “Determinant, orthogonality and row sums verified.”

## Check the finite parts of the upper bound

From this directory run the following commands in order, without Python’s optimization flag.

```sh
python3 -B isolation.py
python3 -B mass.py
python3 -B shape.py
python3 -B tight.py
```

The first two programs check the row bounds used in Sections 3 and 4. The third checks the intermediate bound below 212. The last uses `cutoff.py` and `shape.py` to check the support bounds and final exclusions below 211. The programs verify the finite inequalities. Readers must check the mathematical reductions in the paper separately. The proof has not been formalized in a proof assistant.

## Typeset

Run `tectonic --untrusted bounds73.tex` or run `pdflatex -halt-on-error bounds73.tex` twice. The sign matrix is included in the source. The Python programs are separate supporting material.

## Contributions and status

Josh Hurst directed the project. An AI system selected the problem and Gemini Neon found the matrix. Claude Opus 5.5 and GPT-6.3 Astra sessions checked the construction. GPT-6.3 Astra developed the upper bound and wrote the paper. A separate session of the same model reviewed the upper-bound argument before the manuscript was assembled. This preprint has not undergone external peer review.
