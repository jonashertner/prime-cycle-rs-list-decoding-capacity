# List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles

Standalone monograph, 228 strictly zero-axiom Lean 4.37.1 kernel declarations across 29 modules, exact rational Python verification suite, eleven polynomial certificate JSON tables, C++17 complete list-recovery solver (`cycle.cpp`), C++17 half-rate decoder (`H43.cpp`), and C99 parity scanner (`parity.c`) for:

**List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles: Explicit Inverse-Ackermann Rate, Uniform Contact, Field Separations, and Deterministic Decoding**  
Jonas Hertner (Independent Researcher, ORCID: 0009-0009-4575-8521), December 2026 (Release `v7.0.0`).

## Overview of Main Results

| Regime | Main Result | Scope |
|---|---|---|
| Three-color partial markings (qualitative) | $\min(n/2, n - v) - o(p) \le d$; $2D \ge n - o(p)$; $3A \le p + 2k + o(p)$ | All markings and $0 \le n \le p$, char. 0 |
| Fixed list size $L \ge 2$ and nullity | $\sum_i (\|S_i\| - 1)_+ \le (L - 1)k + o(p)$; full nullity profile $\nu_p(k)$; terminating fixed-$L$ LP | Frantzikinakis (2004) and Host-Kra (2005) with $q$-periodic step-down, char. 0 |
| **Unconditional explicit inverse-Ackermann three-word rate** | **$D > \min(n/2, n - v) - 40p/B(p)$ and $3A < p + 2k + 80p/B(p)$** with computable $B(p) = \max(\{1\} \cup \{b \ge 65{,}536 : F_{b+7}(b) < p\})$ ($F_0(x) = 2^x, F_{j+1}(x) = F_j^{[x]}(x)$); periodic counting $F_5(x)$ via torsion-free carry sumset lift; order-uniform periodic $U^{s+1}$ inverse theorem at $F_{1000}(\max(65{,}536, s, Y))$ via **5 verified repairs** to Manners (`arXiv:1811.00718v2`) | **Unconditional** for all $L = 3$ markings, char. 0 ($p > F_{65543}(65{,}536)$); fixed $L \ge 4$ qualitative; polylog/polynomial saving open |
| Local logarithm, Wronskian, **uniform shear-free $8/15$ contact**, contact approaching $1$, low-weight obstruction & 666-prime scan | $3g^2 \le 9r^2 + 2rp - 6r - 2p$ (any loss $H$); jet dichotomy $g < 8p^{2/3}\lceil\log_2 p\rceil^{1/3}$ outside codim $\ge \lceil\log_2 p\rceil$; **uniform shear-free $8/15$ detecting contact** on $11$ jets for every prime $p \ge 29$, every $r \bmod p$ (including $r = 0, 1, -1$ via Hankel $H_3$), and every nonconstant rational input of degree $< p$ (bidegrees $(3,3), (11,11), (15,15)$ giving contact $\ge 2, 6, 8$, powering to contact $\ge 88$ at $(165, 165)$); Hankel contact fraction $\ge 1 - \sqrt{t/p}$ as $t/p \to 0$ ($t = \min(r, p - r) > 0, j = \lceil\sqrt{tp}\rceil, 2j \le p$); six-stage low-weight obstruction in $W$; dual-shear bidegree-$(9, 9)$ triple contact ($p \ge 13$) and corank $3e \le m$ + motifs; $n - 2D \le 6$ ($7$ at $89$) across all $666$ primes $7 \le p \le 5{,}000$ ($700{,}600{,}198$ profiles) | Uniform $8/15$ unconditional ($p \ge 29$); near-$1$ for $t/p \to 0$; char. 0 |
| Strip Green functions, graph $B(p)$, phase strip rates & edited $U^k$ | $D/p > 1/2 - 2^{-s}$ (order-$h$); sixth-root closed at $9 \cdot 10^{22}$ and $4 \cdot 10^{28}$; $B(5000) = 1$; quadratic ($p^{-c}, M^{160d^2}$) and degree-$s$ polynomial phases ($(\log\log p)^{-c}$); noisy nilpotent jet shear estimate + envelope-free edited-$U^k$ cutoff ($p > C_0$) | Unconditional explicit rates for structured families and edited $U^k$, char. 0 |
| Transfers, sieve, stabilizer & almost-symmetries | $\ell^{b_0} \ge p^{C(p - 1)}$; $\le p^{1/(\lfloor 1/\alpha \rfloor + 1) + o(1)}$ bad $\ell < p^\alpha$; stabilizer $D > 11p/27$ at $\ell \ge p^3, p^9$; $LA \le p + (L - 1)k + \binom{L - 1}{2}t$ in any $\ell \ne p$ with $t(c)/p \le 20/J^2 + 2E$ | Preassigned markings (transfer/sieve); structured (stabilizer); arbitrary $\ell \ne p$ (shifts) |
| **Finite-field transfer failures breaking $65/172$, four fits $> 719p/1000$**, list lifts, Mersenne optimum & exp. lower bound | Strict separation $A_3(\mathbb{F}_q) > A_3(\mathbb{Q}(\zeta_p))$ ($q \le p^6$, $p \le 5{,}000$); exact transfer needs $\ell^{b_0/2} \ge 3^{(p - 3)/2} + 1$; minimal binary cycles $q = 2^{8v} = (17p - 1)^2$ ($v \in \{23, 37\}$, $m \in \{184, 296\}$, $288p^2 < q < p^3$, plus live $p = 257, q = 65{,}536$) break characteristic-zero $65/172$ transfer with **$172D < 65p - 70$** (live $p = 257$: $D = 92$, color sizes $[92, 90, 75]$) and give **four distinct half-rate fits each above $719p/1000$** ($A^2 > (k + 1)p, 4A > p + 3k$; live $p = 257$: four fits at $189$ hits), plus sufficient prime-family criterion ($p = (16^v + 1)/17$, odd $v \ge 21$); $m = 232$ gives $1000D < 381p$ without $172D < 65p - 70$ or nonnegative four-label padding; projective list lifts ($715/12{,}870/24{,}310$ fits; $m = 83$: $32{,}896/1{,}024$ fits); sharp one-exception Mersenne optimum $A_0 = h^2 + h - 2$ over any field | Unconditional finite failures + prime-family criterion; infinite families and split-prime asymptotics stay open |
| Deterministic poly-time decoding, exact cyclic solver & $H_{43}$ | Deterministic $\operatorname{poly}(p, b)$ support search down to $20A \ge 13p$ ($1 \le k < p/2$, $C > 1.31 \cdot 10^{28}$; fixed gap via Jeronimo, `arXiv:2609.05870`); exact C++17 + Python cyclic-prefix and locator-pencil solver `cycle.cpp` / `decode.py` ($0 \le k < A \le p \le 512$, $q \le 2^{31} - 1$) tested at $A = \lceil 13p/20 \rceil$ through $p = 59$ split and $p = 61$ chirp-real ($297{,}006{,}598$ nodes) plus 3-answer $p = 43$ collisions; `H43.cpp` at $p = 43, k = 21, A = 30$ | Zero list-size promise, no conjugate word, no field involution; order-32 is a complexity theorem; `cycle.cpp` has exponential worst-case prefix bound |

For complementary unconditional effective lower bounds covering every prime $p \ge 5$ with zero intermediate prime gaps ($172 D_{\min} \ge 65p - 70$), see [prime-rs-beyond-johnson v8.0.0](https://github.com/jonashertner/prime-rs-beyond-johnson/releases/tag/v8.0.0).

## Repository Layout

- `paper/main.tex`: Standalone pure-black-ink LaTeX manuscript (113 pages A4, compiles with zero errors and zero warnings under Tectonic).
- `paper/prime-cycle-rs-list-decoding-capacity.pdf`: Compiled blank-metadata, linearized, pure-black-ink PDF.
- `verification/`: Complete v1 through v7 verification bundle:
  - **29 Lean 4.37.1 modules (`228/228` strictly zero-axiom `[]`, `leanchecker` exit 0):** 23 baseline modules (`136` declarations: `Certificates.lean`, `Bounds.lean`, `Field.lean`, `Arithmetic.lean`, `Parity43.lean`, `Witness.lean`, `Strip.lean`, `Descent.lean`, `Finite4.lean`, `Reciprocal.lean`, `chirp.lean`, `harmonic4.lean`, `pad4.lean`, `Cycle.lean`, `Finite5.lean`, `Harmonic5.lean`, `Pad5.lean`, `Ratio.lean`, `Finite6.lean`, `Harmonic6.lean`, `Pad6.lean`, `Result6.lean`, `Witness6.lean`) plus 6 v7 modules (`92` declarations: `Field7.lean` [3], `Jet7.lean` [4], `Rate7.lean` [3], `Endpoint7.lean` [7], `Rows.lean` [packing helper], and `Packed7.lean` [75 packed polynomial batches]).
  - **62 exact-rational Python scripts** (`63` in HexagonMath `anc/` including `verify_hexagon_anc.py`) covering `verify.py` through `verify_v7.py`, `contact7.py`, `endpoint7.py`, `hankel7.py`, `jet7.py`, `rate7.py`, `inverse7.py`, `field7.py`, `leanrows.py`, `tables_v7.py`, and all earlier v1..v6 modules, enforced by AST checks forbidding floating-point literals, complex numbers, true division `/`, `eval`, and `exec`.
  - **11 integer/modular polynomial certificate JSON tables:** `cert7_17.json`, `cert7_19.json`, `cert9_29.json`, `cert9_31.json`, `alt9_31.json`, `cert10_26.json`, `cert10_28.json`, `patch.json`, `dual14.json`, `dual16.json`, and `dual26.json`.
  - **Standalone C++17 complete list-recovery solver:** `cycle.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`).
  - **Standalone C++17 half-rate decoder:** `H43.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`).
  - **Standalone C99 parity scanner:** `parity.c` (compiles cleanly with `-std=c99 -O3 -Wall -Wextra -Werror`, reproduces all 666 rows and 700,600,198 parity profiles of `bounds.csv` byte-for-byte in ~15 seconds).
  - **CSV, JSONL, and reference logs:** `bounds.csv`, `generic.csv`, `overlap.csv`, `totals.csv`, `totals_v3.csv`, `totals_v4.csv`, `totals_v5.csv`, `totals_v6.csv`, `totals_v7.csv`, `comparisons.csv`, `benchmark.csv`, `extended.csv`, `examples.jsonl`, `axioms.txt` (228 zero-axiom lines), `verification.txt` through `verification_v7.txt`, `cycle_v5.txt`, `h43.txt`, `fieldcheck.txt`, `high.txt`, `preamble.txt`, `samples.txt`.
  - **Modular proof notes** (including `contact7.md`, `jet7.md`, `rate7.md`, `inverse7.md`, `field7.md`, plus all v1..v6 notes), portable replay runner `run.sh`, and `SHA256SUMS`.

## Deterministic Reproduction

Requires Python 3.12+ (standard library only), C99 and C++17 compilers (`clang`/`clang++` or `gcc`/`g++`), POSIX shell, and Lean 4.24.0 through 4.37.x with `Std` (plus `leanchecker` and `tectonic` optionally).

```sh
cd verification
sh run.sh --quick     # hashes, 228/228 zero-axiom Lean + leanchecker, corrupt-row rejection, cycle.cpp, H43.cpp, v1..v7 Python controls, 63-prime C99 check
sh run.sh --extended  # quick replay plus p=59 split and p=61 chirp-real cycle.cpp counter verification against extended.csv
sh run.sh             # full replay including all 666 primes (700,600,198 parity profiles) in C99
```

All modes end with `EXACT_DIFF_ZERO`. To rebuild the PDF:

```sh
cd paper
tectonic -X compile main.tex
```

## Verification Boundary

All 228 named Lean 4 declarations across the 29 modules report zero axiom dependencies (`[]`) and pass `leanchecker` with exit 0 (and a corrupt-row `+1` tamper test in `Packed140097` is rejected by the kernel). They certify finite modular Hankel witnesses, abstract kernel implications, symbolic natural-number reductions, cleared-denominator spectral, secant, strip, Wronskian, jet-gap, shear-cancellation, graph-score, branching, order-sum, cyclic-prefix, interpolation, pivot-corank, path-digit, one-exception Plotkin, cyclic-carry, and half-contact margins, all 62 gap-8 profiles at $p = 43$, explicit degree-4 and degree-7 witnesses, the 7,653- and 7,795-bit Sylvester Bezout elimination, all 75 packed pole/shift/endpoint batches for `dual14.json`, `dual16.json`, and `dual26.json`, the two integer Bezout identities and five common-root certificates in `Endpoint7.lean`, and the local $\mathbb{F}_{16}$ tables and $m \in \{184, 296\}$ minimal-binary transfer failures in `Field7.lean`. The ergodic, analytic strip, local-logarithm, jet-codimension, periodic-counting, order-uniform inverse-theorem, algebraic-family, sieve, complexity, and full C++17/C99 proofs remain written mathematics audited alongside exact-rational Python controls and compiled replays. The inverse-theorem architecture builds on Manners (`arXiv:1811.00718v2`, with five explicitly verified repairs), Candela and Sisask (`arXiv:1212.3681v2`), and Green and Tao (`arXiv:0709.3562v6`); the arbitrary fixed-gap decoder extension invokes F. G. Jeronimo (`arXiv:2609.05870`, September 2026 / ECCC TR26-169).

## License

The manuscript (`paper/`) and modular proof notes are licensed under CC BY 4.0. All Lean 4, Python, JSON certificate, C++17, C99, and shell verification source code (`verification/*.lean`, `verification/*.py`, `verification/*.json`, `verification/cycle.cpp`, `verification/H43.cpp`, `verification/parity.c`, `verification/run.sh`) is licensed under the MIT License. See `LICENSE`.
