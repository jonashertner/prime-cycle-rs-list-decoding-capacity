# List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles

Standalone manuscript, Lean 4 kernel certificates, and exact rational Python verification suite for:

**List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles: Stationary Bandwidth, Local Logarithm Obstructions, and Finite-Field Transfers**  
Jonas Hertner (Independent Researcher, ORCID: 0009-0009-4575-8521), December 2026 (Release `v2.0.0`).

## Overview of Main Results

| Regime | Main Result | Scope |
|---|---|---|
| Three-color partial markings | $\min(n/2, n-v) - o(p) \le d$; $2D \ge n - o(p)$; $3A \le p + 2k + o(p)$ | All markings and $0 \le n \le p$, char. 0 |
| Fixed list size $L \ge 2$ and nullity | $\sum_i (\|S_i\| - 1)_+ \le (L-1)k + o(p)$; full nullity profile $\nu_p(k)$ | Two independent ergodic foundations: Frantzikinakis (2004) and Host-Kra (2005) with $q$-periodic step-down |
| Fixed-$L$ terminating cutoff search | Rational discrete-Laplacian LP certificates for any fixed $L \ge 2$ and $\eta > 0$ | Existence and termination proof; 4 replayed certificates + radius-2 $(1517, 3125, -1/20)$ check |
| Local logarithm & differential Hankel | $r=1 \Rightarrow 2D+1 \ge n$; $m(g-m+1) \le r + (m^2+1)H$; repeated-pole refinement | Unconditional for every odd prime $p$, char. 0; sixth-root reduced obstruction $(X^{2q}+\mu, X^q)$ |
| Next logarithmic diagonals | Centered $c_2 \ne 0$ or $c_3 \ne 0 \Rightarrow 6g \le p+11$ ($27D > 11p$ for all $p \ge 7$ with census); unconditional $18D \ge 8n - p - 3$ ($p \ge 9 \cdot 10^{14}$) | Char. 0; conditional half-rate cutoff past Johnson for $p \ge 5000$ when $120H \le p$ |
| 60-prime certification | $n - 2D \le b_p \le 7$; full $D/p \ge 13/31 > 11/27$; 51 primes past Johnson at $R=1/2$ | All 60 primes $7 \le p \le 307$, char. 0 (211,572 profiles, 158,550 orthogonal polynomials) |
| Cubic Hankel spectral filters | Four Jackson-Weil rows: $R/p > 392/1000$ ($9 \cdot 10^{14}$), $> 408/1000 > 11/27$ ($10^{20}$), $> 417/1000$ ($4 \cdot 10^{24}$), $> 4244/10000$ ($10^{28}$) | Cuts explicit cubic $D > 11p/27$ threshold from $10^{28}$ to $p \ge 10^{20}$; all 29 primes $7 \le p \le 307$ checked |
| Finite-characteristic transfer & sieve | $\ell^{b_0} \ge p^{C(p-1)} \Rightarrow A/p \le 7/10$ at $R=1/2$ ($C=5$); at most $p^{1/(\lfloor 1/\alpha \rfloor + 1) + o(1)}$ bad $\ell < p^\alpha$ on preassigned markings; cubic bad-prime product $< p^{10}$ ($p \ge 10^{28}$) | Quantified transfer and simultaneous bucket sieve for preassigned markings |
| Small-field obstruction families | Mersenne ($p = 524,287$ over $\mathbb{F}_{2^{19}}$: $D = 174,763$, $A = 393,214$), projective spaces, $q = 2p \pm 1$ hitting $\lfloor (13p - 19)/18 \rfloor > 1/\sqrt{2}$; plus prescribed-marking $p=31/\mathbb{F}_{32}$ and $p=53/\mathbb{F}_{107}$ | Refutes unrestricted small-characteristic transfer on free markings |

For unconditional effective lower bounds covering every prime $p \ge 5$ without intermediate prime gaps ($172 D_{\min} \ge 65p - 70$), see the complementary companion release [prime-rs-beyond-johnson v8.0.0](https://github.com/jonashertner/prime-rs-beyond-johnson/releases/tag/v8.0.0).

## Repository Layout

- `paper/main.tex`: Standalone pure-black-ink LaTeX manuscript (44 pages A4, compiles with zero warnings under Tectonic).
- `paper/prime-cycle-rs-list-decoding-capacity.pdf`: Compiled blank-metadata linearized PDF.
- `verification/`: Complete v1 + v2 verification bundle, including:
  - `Certificates.lean` (36 declarations), `Bounds.lean` (11 declarations), and `Field.lean` (4 declarations, using structurally recursive `hitsAt` for zero-axiom compatibility on both Lean 4.24.0 and Lean 4.37.1): **51/51** named Lean 4 kernel declarations reporting zero axiom dependencies, verified by external `leanchecker`.
  - 18 exact-rational Python scripts (`verify.py`, `verify_v2.py`, `character.py`, `cutoff.py`, `diagonal.py`, `fieldrank.py`, `generic.py`, `makelean.py`, `overlap.py`, `packagecheck.py`, `pade2.py`, `rigidity.py`, `sample.py`, `search.py`, `sieve.py`, `small.py`, `spectral.py`, `window.py`) guarded by strict AST checks forbidding floating-point literals, complex numbers, true division `/`, `eval`, and `exec`.
  - CSV ledgers (`generic.csv`, `overlap.csv`, `totals.csv`, `comparisons.csv`).
  - Byte-for-byte reference outputs (`axioms.txt`, `fieldcheck.txt`, `high.txt`, `preamble.txt`, `samples.txt`, `verification.txt`, `verification_v2.txt`).
  - Modular proof notes (`band.md`, `higher.md`, `overlap.md`, `generic.md`, `rigidity.md`, `character.md`, `fieldrank.md`, `transfer.md`, `cutoff.md`, `verification.md`, `referee.md`, `pade2.md`, `diagonal.md`, `search.md`, `sieve.md`, `small.md`, `spectral.md`, `README.md`).
  - `run.sh` and `SHA256SUMS`: One-command deterministic replay script (accepts Lean 4.24.0 or Lean 4.37.1).

## Deterministic Reproduction

Requires Python 3.12+ (standard library only), a POSIX shell, and Lean 4.24.0 or Lean 4.37.1 with `Std` (and optionally `leanchecker` and `tectonic`).

```sh
cd verification
sh run.sh --quick
```

A successful run verifies all file SHA-256 hashes (`HASHES_PASS`), compiles `Certificates.lean`, `Bounds.lean`, and `Field.lean` confirming byte-for-byte agreement with all 51 zero-axiom lines in `axioms.txt` (`LEAN_KERNEL_PASS 51`), runs the complete v1 and v2 exact-rational Python suites plus the radius-2 `(1517, 3125, -1/20)` search replay, and ends with `EXACT_DIFF_ZERO`.

To verify all three Lean modules with the external `leanchecker`:

```sh
cd verification
lean -s 65536 -o /tmp/Certificates.olean Certificates.lean
lean -s 65536 -o /tmp/Bounds.olean Bounds.lean
lean -s 65536 -o /tmp/Field.olean Field.lean
LEAN_PATH=/tmp leanchecker Certificates
LEAN_PATH=/tmp leanchecker Bounds
LEAN_PATH=/tmp leanchecker Field
```

To rebuild the PDF from `paper/main.tex`:

```sh
cd paper
tectonic -X compile main.tex
```

## Verification Boundary

All 51 named Lean 4 declarations across `verification/Certificates.lean` (36), `verification/Bounds.lean` (11), and `verification/Field.lean` (4) report zero axiom dependencies (`[]`) and cover explicit modular Hankel witnesses, abstract Hankel kernel implications, symbolic natural-number reductions, four cleared-denominator spectral filters, half-rate arithmetic, explicit finite-field word evaluations, and parameter inequalities. The ergodic (Frantzikinakis and Host-Kra), analytic, local-logarithm, differential Hankel, next-diagonal, algebraic-family, and sieve proofs remain written mathematics audited alongside exact-rational Python controls.

## License

The manuscript (`paper/`) and prose proof notes are licensed under CC BY 4.0. All Lean 4 and Python verification source code (`verification/*.lean`, `verification/*.py`, `verification/run.sh`) is licensed under the MIT License. See `LICENSE`.
