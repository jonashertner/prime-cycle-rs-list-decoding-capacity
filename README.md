# List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles

Standalone monograph, 109 strictly zero-axiom Lean 4.37.1 kernel declarations, exact rational Python verification suite, C++17 complete list-recovery solver (`cycle.cpp`), C++17 half-rate decoder (`H43.cpp`), and C99 parity scanner (`parity.c`) for:

**List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles: Bandwidth Descent, Strip and Ramification Bounds, Field Separations, and Deterministic Decoding**  
Jonas Hertner (Independent Researcher, ORCID: 0009-0009-4575-8521), December 2026 (Release `v5.0.0`).

## Overview of Main Results

| Regime | Main Result | Scope |
|---|---|---|
| Three-color partial markings | $\min(n/2, n - v) - o(p) \le d$; $2D \ge n - o(p)$; $3A \le p + 2k + o(p)$ | All markings and $0 \le n \le p$, char. 0 |
| Fixed list size $L \ge 2$ and nullity | $\sum_i (\|S_i\| - 1)_+ \le (L - 1)k + o(p)$; full nullity profile $\nu_p(k)$; terminating fixed-$L$ LP | Frantzikinakis (2004) and Host-Kra (2005) with $q$-periodic step-down, char. 0 |
| Local logarithm, ramification Wronskian, jet dichotomy, ratio test & 666-prime parity scan | $3g^2 \le 9r^2 + 2rp - 6r - 2p$ (any loss $H$); bihomogeneous jet dichotomy $g < 8p^{2/3}\lceil\log_2 p\rceil^{1/3}$ ($Kg < 7p$, $K \ge 12$) outside an explicit codimension-$\ge \lceil\log_2 p\rceil$ locus + ratio test ruling out lowest weight $w_0$ ($\F_{101}$ weight-8 witness survives); $n - 2D \le 6$ (except $\le 7$ at $89$) across all 666 primes $7 \le p \le 5,000$ (700,600,198 profiles); $18D \ge 8n - p - 3$ ($p \ge 9 \cdot 10^{14}$) | Arbitrary markings, char. 0; jet dichotomy conditional on avoiding exceptional locus (uniform nonvanishing open) |
| Strip Green functions, graph $B(p)$, phase strip rates & finite harmonic reduction | $D/p > 1/2 - 2^{-s}$ (order-$h$); sixth-root closed at $9 \cdot 10^{22}$ and $4 \cdot 10^{28}$; $B(5000) = 1$; arbitrary-resonance quadratic ($p^{-c}$, $M^{160d^2}$) and degree-$s$ polynomial phases ($(\log\log p)^{-c}$); finite harmonic reduction on noisy nilpotent Haar jets with explicit shear estimate, adversarial edits, and envelope-free absolute cutoff for an edited Gowers $U^k$ uniformity class ($p > C_0$) | All markings ($B(p)$, or relative to external envelope $G$); edited $U^k$ class absolute, char. 0 |
| Transfers, sieve, stabilizer & almost-symmetries | $\ell^{b_0} \ge p^{C(p - 1)}$; $\le p^{1/(\lfloor 1/\alpha \rfloor + 1) + o(1)}$ bad $\ell < p^\alpha$; stabilizer $D > 11p/27$ at $\ell \ge p^3$ (cubic) and $\ell \ge p^9$ (sixth-root); $LA \le p + (L - 1)k + \binom{L - 1}{2}t$ in any $\ell \ne p$ with $t(c)/p \le 20/J^2 + 2E$ | Preassigned markings (transfer/sieve); structured (stabilizer); arbitrary $\ell \ne p$ (shifts) |
| Field separations, short orbits, minimal binary projective pairs & exp. lower bound | Strict separation $A_3(\F_q) > A_3(\Q(\zeta_p))$ ($q \le p^6$, $p \le 5,000$); exact transfer needs $\ell^{b_0/2} \ge 3^{(p - 3)/2} + 1$; short orbits ($p^3 < q < p^4$, $3A - p - 2k > p/49$, $2^{152}$, below Johnson); minimal binary projective trace pairs ($288p^2 < q < p^3$, $40A > 29p$, up to $q = 2^{232} > 10^{12}p^2$) + live $p = 257$, $q = 65,536$ ($190, 190, 189$ and $177, 177, 177$); binary pencils to $m = 83$ ($q = 167p + 1$, 32,767 fits); orbit-width gap and resultant barrier | Unconditional finite counterexamples to a two-fit cap and 3-message Singleton inequality (consistent with Johnson list bound); infinite families and split-prime asymptotics stay open |
| Deterministic poly-time decoding, exact cyclic solver & $H_{43}$ | Deterministic $\operatorname{poly}(p, b)$ support search down to $20A \ge 13p$ ($1 \le k < p/2$, $C > 1.31 \cdot 10^{28}$; fixed gap via Jeronimo, `arXiv:2609.05870`); exact C++17 + Python cyclic-prefix and locator-pencil solver `cycle.cpp` / `decode.py` ($0 \le k < A \le p \le 512$, $q \le 2^{31} - 1$) tested at $A = \lceil 13p/20 \rceil$ through $p = 59$ split and $p = 61$ chirp-real ($297,006,598$ nodes) plus 3-answer $p = 43$ collisions; `H43.cpp` at $p = 43, k = 21, A = 30$ | Zero list-size promise, no conjugate word, no field involution; order-32 is a complexity theorem; `cycle.cpp` has exponential worst-case prefix bound |

For complementary unconditional effective lower bounds covering every prime $p \ge 5$ with zero intermediate prime gaps ($172 D_{\min} \ge 65p - 70$), see [prime-rs-beyond-johnson v8.0.0](https://github.com/jonashertner/prime-rs-beyond-johnson/releases/tag/v8.0.0).

## Repository Layout

- `paper/main.tex`: Standalone pure-black-ink LaTeX manuscript (91 pages A4, compiles with zero errors and zero warnings under Tectonic).
- `paper/prime-cycle-rs-list-decoding-capacity.pdf`: Compiled blank-metadata, linearized, pure-black-ink PDF.
- `verification/`: Complete v1 + v2 + v3 + v4 + v5 verification bundle:
  - **18 Lean 4.37.1 modules (`109/109` strictly zero-axiom `[]`, `leanchecker` exit 0):** `Certificates.lean` (36), `Bounds.lean` (11), `Field.lean` (4), `Arithmetic.lean` (9), `Parity43.lean` (2), `Witness.lean` (3), `Strip.lean` (8), `Descent.lean` (5), `Finite4.lean` (3), `Reciprocal.lean` (2), `chirp.lean` (3), `harmonic4.lean` (4), `pad4.lean` (4), `Cycle.lean` (4), `Finite5.lean` (3), `Harmonic5.lean` (4), `Pad5.lean` (2), and `Ratio.lean` (2).
  - **43 exact-rational Python scripts** (`verify.py`, `verify_v2.py`, `verify_v3.py`, `verify_v4.py`, `verify_v5.py`, `cases.py`, `decode.py`, `live.py`, `triple5.py`, `finite5.py`, `harmonic5.py`, `pad5.py`, `reciprocal5.py`, `tables_v5.py`, plus all 29 v1..v4 modules) enforced by AST checks forbidding floating-point literals, complex numbers, true division `/`, `eval`, and `exec`.
  - **Standalone C++17 complete list-recovery solver:** `cycle.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`, driven by `decode.py` on `examples.jsonl`, `live.py`, and `triple5.py`).
  - **Standalone C++17 half-rate decoder:** `H43.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`, verifies both the $\mathbb{F}_{173}$ and chirp-real $\mathbb{Q}(\zeta_{43})$ runs at $p = 43, k = 21, A = 30$).
  - **Standalone C99 parity scanner:** `parity.c` (compiles cleanly with `-std=c99 -O3 -Wall -Wextra -Werror`, reproduces all 666 rows and 700,600,198 parity profiles of `bounds.csv` byte-for-byte in ~15 seconds).
  - **CSV, JSONL, and reference logs:** `bounds.csv`, `generic.csv`, `overlap.csv`, `totals.csv`, `totals_v3.csv`, `totals_v4.csv`, `totals_v5.csv`, `comparisons.csv`, `benchmark.csv`, `extended.csv`, `examples.jsonl`, `axioms.txt` (109 zero-axiom lines), `verification.txt`, `verification_v2.txt`, `verification_v3.txt`, `verification_v4.txt`, `verification_v5.txt`, `cycle_v5.txt`, `h43.txt`, `fieldcheck.txt`, `high.txt`, `preamble.txt`, `samples.txt`.
  - **Modular proof notes** (with all referee errata corrected in `split.md`, `decoder.md`, `harmonic4.md`, `pad5.md`, and `reciprocal5.md`), portable replay runner `run.sh`, and `SHA256SUMS`.

## Deterministic Reproduction

Requires Python 3.12+ (standard library only), C99 and C++17 compilers (`clang`/`clang++` or `gcc`/`g++`), POSIX shell, and Lean 4.24.0 through 4.37.x with `Std` (plus `leanchecker` and `tectonic` optionally).

```sh
cd verification
sh run.sh --quick     # hashes, 109/109 zero-axiom Lean + leanchecker, cycle.cpp (first 5 rows + 3-answer length-43), H43.cpp, v1..v5 Python controls, 63-prime C99 check
sh run.sh --extended  # quick replay plus p=59 split and p=61 chirp-real cycle.cpp counter verification against extended.csv
sh run.sh             # full replay including all 666 primes (700,600,198 parity profiles) in C99
```

All modes end with `EXACT_DIFF_ZERO`. To run the interactive solver directly on `examples.jsonl`:

```sh
cd verification
c++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic cycle.cpp -o /tmp/primecycle5
python3 -B decode.py --solver /tmp/primecycle5 < examples.jsonl
```

To rebuild the PDF:

```sh
cd paper
tectonic -X compile main.tex
```

## Verification Boundary

All 109 named Lean 4 declarations across the 18 modules report zero axiom dependencies (`[]`) and pass `leanchecker` with exit 0. They certify finite modular Hankel witnesses, abstract kernel implications, symbolic natural-number reductions, cleared-denominator spectral/secant/strip/Wronskian/jet-gap/shear-cancellation/graph-score/branching/order-sum/cyclic-prefix/interpolation margins, all 62 gap-8 profiles at $p = 43$, explicit weight-8 ratio coefficients, and explicit finite-field, chirp-real, and minimal-binary orbit witnesses. The ergodic, analytic strip, local-logarithm, jet-codimension, external inverse-theorem, algebraic-family, sieve, complexity, and full C++17/C99 proofs remain written mathematics audited alongside exact-rational Python controls and compiled replays. The external harmonic envelope references Manners (`arXiv:1811.00718v2`), Candela and Sisask (`arXiv:1212.3681v2`), and Green and Tao (`arXiv:0709.3562v6`); the arbitrary fixed-gap decoder extension invokes F. G. Jeronimo (`arXiv:2609.05870`, September 2026 / ECCC TR26-169). The deterministic `20A >= 13p` decoder, `cycle.cpp`, `H43.cpp`, and the edited $U^k$ cutoff are 100% self-contained.

## License

The manuscript (`paper/`) and modular proof notes are licensed under CC BY 4.0. All Lean 4, Python, C++17, C99, and shell verification source code (`verification/*.lean`, `verification/*.py`, `verification/cycle.cpp`, `verification/H43.cpp`, `verification/parity.c`, `verification/run.sh`) is licensed under the MIT License. See `LICENSE`.
