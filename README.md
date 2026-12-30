# List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles

Standalone manuscript, Lean 4 kernel certificates, and exact rational Python verification suite for:

**List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles: Stationary Bandwidth, Local Logarithm Obstructions, and Finite-Field Transfers**  
Jonas Hertner (Independent Researcher, ORCID: 0009-0009-4575-8521), December 2026.

## Overview of Main Results

| Regime | Main Result | Scope |
|---|---|---|
| Three-color partial markings | $\min(n/2, n-v) - o(p) \le d$; $2D \ge n - o(p)$; $3A \le p + 2k + o(p)$ | All markings and $0 \le n \le p$, char. 0 |
| Arbitrary fixed list size $L \ge 2$ | $\sum_i (\|S_i\| - 1)_+ \le (L-1)k + o(p)$; $LA \le p + (L-1)k + o(p)$ | Each fixed $L \ge 2$, char. 0, all overlaps |
| Whole nullity profile | $\nu_p(k) = \max_W ((k+1)\dim W - \sum_i \operatorname{codim}_W(W \cap U_i)) + o(p)$ | Fixed $m$, finite rational alphabet, all $k < p$ |
| Quantified finite transfer | $p^{md(d-1)/2}\ell^{b_0(d-d_\ell)} \le (Bd)^{md(p-1)/2}$; $C=5 \Rightarrow A/p \le 7/10$ at $R=1/2$ | Characteristic $\ell \ne p$ with $\ell^{b_0} \ge p^{C(p-1)}$ |
| Local $p$-adic logarithm | $r=1 \Rightarrow 2D+1 \ge n$, $3A \le p+2k+1$; general $r \Rightarrow 9D \ge 4n+2\beta-3r$ | Unconditional for every prime $p \ge 7$, char. 0 |
| 60-prime certification | $n - 2D \le b_p \le 7$; full $D/p \ge 13/31 > 11/27$; 51 primes past Johnson at $R=1/2$ | All 60 primes $7 \le p \le 307$, char. 0 (211,572 profiles) |
| Cubic Hankel spectral bound | $\operatorname{rank} H > 52p/125 > 11p/27$ ($p \ge 10^{28}$); $\operatorname{rank} H = (p-1)/2 - o(p)$ | Cubic coloring, $p \equiv 1 \pmod 3$ |
| Cubic finite transfer | $\ell^{2\Delta} \le p^{(p+2)/3}$; $D > 11p/27$ for $p \ge 10^{28}$, $\ell \ge p^{20}$ | All $\ell \ne p$ checked across 29 cubic primes $7 \le p \le 307$ |
| Explicit counterexamples | $p = 31$ over $\mathbb{F}_{32}$ ($D = 12$, 10 roots); $p = 53$ over $\mathbb{F}_{107}$ (3 codewords, 36 hits) | Refutes unrestricted small-characteristic transfer |
| Terminating cutoff search | Rational discrete-Laplacian LP certificates for any rational slack $\eta > 0$ | Existence and termination proof only |

For unconditional effective lower bounds covering every prime $p \ge 5$ without intermediate prime gaps ($172 D_{\min} \ge 65p - 70$), see the complementary companion release [prime-rs-beyond-johnson v8.0.0](https://github.com/jonashertner/prime-rs-beyond-johnson/releases/tag/v8.0.0).

## Repository Layout

- `paper/main.tex`: Standalone pure-black-ink LaTeX manuscript (36 pages A4, compiles with zero warnings under Tectonic).
- `paper/prime-cycle-rs-list-decoding-capacity.pdf`: Compiled blank-metadata linearized PDF.
- `verification/`: Complete original verification bundle, including:
  - `Certificates.lean`: 36 named Lean 4 kernel declarations (all 36 report zero axiom dependencies, verified under Lean 4.37.1 and `leanchecker`).
  - `verify.py`, `character.py`, `cutoff.py`, `fieldrank.py`, `generic.py`, `makelean.py`, `overlap.py`, `rigidity.py`, `sample.py`, `window.py`: Zero-dependency exact rational Python scripts (strict AST guard forbidding floating-point literals, complex numbers, true division `/`, `eval`, and `exec`).
  - `generic.csv`, `overlap.csv`, `totals.csv`: Complete 60-prime ledgers.
  - `axioms.txt`, `fieldcheck.txt`, `high.txt`, `preamble.txt`, `samples.txt`, `verification.txt`: Byte-for-byte reference outputs.
  - Modular proof notes (`band.md`, `higher.md`, `overlap.md`, `generic.md`, `rigidity.md`, `character.md`, `fieldrank.md`, `transfer.md`, `cutoff.md`, `verification.md`, `README.md`).
  - `run.sh` and `SHA256SUMS`: One-command deterministic replay script (accepts Lean 4.24.0 or Lean 4.37.1).

## Deterministic Reproduction

Requires Python 3.12+ (standard library only), a POSIX shell, and Lean 4.24.0 or Lean 4.37.1 with `Std` (and optionally `leanchecker` and `tectonic`).

```sh
cd verification
sh run.sh --quick
```

A successful run verifies all file SHA-256 hashes (`HASHES_PASS`), runs `Certificates.lean` and confirms byte-for-byte agreement with all 36 zero-axiom lines in `axioms.txt` (`LEAN_KERNEL_PASS 36`), regenerates `Certificates.lean` and every CSV/control output in memory (`EXACT_CONTROLS_PASS`), and ends with `EXACT_DIFF_ZERO`.

To verify the Lean kernel output with the external `leanchecker`:

```sh
cd verification
lean -s 65536 -o /tmp/Certificates.olean Certificates.lean
LEAN_PATH=/tmp leanchecker Certificates
```

To rebuild the PDF from `paper/main.tex`:

```sh
cd paper
tectonic -X compile main.tex
```

## Verification Boundary

All 36 named Lean 4 declarations in `verification/Certificates.lean` report zero axiom dependencies and cover explicit modular Hankel witnesses (`seven`, `rankData13` through `rankData307`), abstract Hankel kernel implications (`vanishingStream`, `hankelKernel`), symbolic overlap counting (`overlapBound`), explicit finite-field counterexamples (`binary31`, `split53`), and cleared-denominator spectral and transfer inequalities (`spectralNumerics`, `transferMargins`). The analytic proofs (Sections 2, 3, 4, 6, and 8), the local $p$-adic logarithm reduction (Section 5), and the 211,572-profile Python enumeration are mathematical and exact-rational proofs rather than end-to-end Lean formalizations.

## License

The manuscript (`paper/`) and prose proof notes are licensed under CC BY 4.0. All Lean 4 and Python verification source code (`verification/*.lean`, `verification/*.py`, `verification/run.sh`) is licensed under the MIT License. See `LICENSE`.
