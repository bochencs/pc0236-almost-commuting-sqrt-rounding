# PC-236 · Optimal square-root rounding of almost-commuting qubit Hamiltonians

**Bo Chen · University of Hong Kong** — [Physics Commons, Quantum PCP](https://openrsi.foundation/openrsi-physics/#commons/p/PC-236) · Partial result

How close is a sum of almost-commuting two-local terms to a sum of exactly
commuting ones? For Hermitian contractions on distinct supports of at most
two qubits, let $\delta$ bound all pairwise commutator norms. The worst-case
distance in **total operator norm** is of order $m\sqrt\delta$, independently
of the interaction degree.

| Result | Guarantee |
| --- | --- |
| Rounding on the original supports | Total error at most $2m\sqrt{3\delta}$ |
| NP containment for average energy | Promise gap at least $4\sqrt{3\delta}$ plus inverse-polynomial slack |
| Lower bound even with new comparison edges | At least $m\sqrt\delta/4$ on disjoint triples for even $m$, $0<\delta\le1/2$ |

[Read the proof](PROOF.md). The second-strongest incident group sets the
common axis. This limits the cost of rotating that group while its pivot
controls every other group. For the lower bound, two product states over
triples detect errors with a common sign while giving identical expectations
on all edges between triples.

Faisal–Natarajan–Poremba, [arXiv:2605.26096v4](https://arxiv.org/abs/2605.26096v4)
(November 30, 2026), prove $200m\delta^{1/3}$ total error (Theorem 5.1) and
NP containment above $400\delta^{1/3}$ with inverse-polynomial slack
(Corollary 6.2). They identify square-root rounding as open in Section 1.5
and give the three-qubit $\sqrt\delta/2$ termwise obstruction in Appendix A,
Corollary A.2. The proof here resolves the optimal-exponent rounding question,
not the full constant-gap Quantum PCP conjecture.

## Reproduce the checks

Use Python 3.13 (reference run: 3.13.13), a C++ compiler named `clang++` on
`PATH` or specified by `CXX`, and a POSIX shell. From this directory:

```sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
work=$(mktemp -d)
python -B scripts/certify_qpcp.py > "$work/intervals.txt" && cmp outputs/intervals.txt "$work/intervals.txt"
python -B scripts/stress_verify.py > "$work/stress_verify.txt" && cat "$work/stress_verify.txt"
```

Both programs write to standard output; redirect to the corresponding file
in `outputs/` to regenerate it. Run with assertions enabled. The stored
transcripts are reference runs; solver, compiler and linear algebra differences
can change floating-point digits and the number of precision retries.

- `certify_qpcp.py` (seed 236) encloses scalar constants at 65 working digits.
  Its alternating pivot search, spectra and SDP comparisons are numerical.
  `E` means erasure and `D` dephasing. The archived `lower prefactor` is the
  weaker commutator-expansion estimate, not the sharp FNP termwise constant.
  The transcript also retains auxiliary covariance and overlap checks.
- `stress_verify.py` (seed 2361701) solves the qubit pivot optimization by
  diagonalizing the quadratic form on the Bloch sphere and checking its dual
  value. It tests 1,000 instances each of cycles, stars, repeated-edge groups,
  skewed triangles, nearly degenerate blocks and dense triangles. Repeated
  edges test only cross-group commutation. The run checks 4,982 full sums
  directly and all 6,000 by summing term errors.
- The stress test checks symbolic boundary identities and revisits compressed
  commutators at 60 decimal digits. Ratios use budgets above $10^{-11}$ with
  absolute error tolerance $3\times10^{-13}$. Three floating-point outsider
  ratios above $1+10^{-8}$ returned one to 35 significant digits on retry.
  A six-qubit test also evaluates the total-sum witnesses with an extra edge.
  The universal inequalities are proved analytically in `PROOF.md`.

`SHA256SUMS` covers all distribution files except itself and the editable
submission draft `ISSUE_BODY.md`.
