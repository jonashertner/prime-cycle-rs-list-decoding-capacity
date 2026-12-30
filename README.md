# List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles

Standalone monograph, 136 strictly zero-axiom Lean 4.37.1 kernel declarations, exact rational Python verification suite, eight polynomial certificate JSON tables, C++17 complete list-recovery solver (`cycle.cpp`), C++17 half-rate decoder (`H43.cpp`), and C99 parity scanner (`parity.c`) for:

**List-Decoding Capacity for Plain Reed-Solomon Codes on Prime Cycles: Bandwidth Descent, Strip and Ramification Bounds, Field Separations, and Deterministic Decoding**  
Jonas Hertner (Independent Researcher, ORCID: 0009-0009-4575-8521), December 2026 (Release `v6.0.0`).

## Overview of Main Results

| Regime | Main Result | Scope |
|---|---|---|
| Three-color partial markings | $\min(n/2, n - v) - o(p) \le d$; $2D \ge n - o(p)$; $3A \le p + 2k + o(p)$ | All markings and $0 \le n \le p$, char. 0 |
| Fixed list size $L \ge 2$ and nullity | $\sum_i (\|S_i\| - 1)_+ \le (L - 1)k + o(p)$; full nullity profile $\nu_p(k)$; terminating fixed-$L$ LP | Frantzikinakis (2004) and Host-Kra (2005) with $q$-periodic step-down, char. 0 |
| Local logarithm, Wronskian, uniform triple-contact witnesses, corank obstruction & 666-prime parity scan | $3g^2 \le 9r^2 + 2rp - 6r - 2p$ (any loss $H$); jet dichotomy $g < 8p^{2/3}\lceil\log_2 p\rceil^{1/3}$ ($Kg < 7p$, $K \ge 12$) outside codim-$\ge \lceil\log_2 p\rceil$ locus; uniform dual-shear triple-contact bidegree-$(9, 9)$ witnesses on 12 jets for every prime $p \ge 13$ and every $r \bmod p$ (contact $\ge 3\lfloor \ell/9 \rfloor$ in bidegree $(\ell, \ell)$, degree-10 composite-ring patch); convolution-determinant corank $3e \le m$ ($m \le \min(r, p - r)$) + exact pivot test + unbounded-multiplicity corank-1 motifs (even with both shears); $n - 2D \le 6$ (except 7 at 89) across all 666 primes $7 \le p \le 5,000$ (700,600,198 profiles); $18D \ge 8n - p - 3$ ($p \ge 9 \cdot 10^{14}$) | Uniform triple contact unconditional ($p \ge 13$); contact approaching $\ell$ for the rate target stays open; char. 0 |
| Strip Green functions, graph $B(p)$, phase strip rates, harmonic repairs & conditional inverse-Ackermann rate | $D/p > 1/2 - 2^{-s}$ (order-$h$); sixth-root closed at $9 \cdot 10^{22}$ and $4 \cdot 10^{28}$; $B(5000) = 1$; arbitrary-resonance quadratic ($p^{-c}$, $M^{160d^2}$) and degree-$s$ polynomial phases ($(\log\log p)^{-c}$); noisy nilpotent jet shear estimate + envelope-free edited-$U^k$ cutoff ($p > C_0$); 1-variable Kronecker path encoding; counterexample ($p = 1,000,000,007$) and positive replacement for Manners Claim 3.6.5; direct averaging kernel for Manners Claim 5.4.4; explicit disjunction giving conditional inverse-Ackermann rate $D/p > \min(\alpha/2, \alpha - v) - 40/B_{\mathrm{Ack}}(p)$ | Edited $U^k$ class and repairs unconditional; inverse-Ackermann rate conditional on uniform primitive-recursive cyclic-inverse and 1-variable Leibman majorants, char. 0 |
| Transfers, sieve, stabilizer & almost-symmetries | $\ell^{b_0} \ge p^{C(p - 1)}$; $\le p^{1/(\lfloor 1/\alpha \rfloor + 1) + o(1)}$ bad $\ell < p^\alpha$; stabilizer $D > 11p/27$ at $\ell \ge p^3$ (cubic) and $\ell \ge p^9$ (sixth-root); $LA \le p + (L - 1)k + \binom{L - 1}{2}t$ in any $\ell \ne p$ with $t(c)/p \le 20/J^2 + 2E$ | Preassigned markings (transfer/sieve); structured (stabilizer); arbitrary $\ell \ne p$ (shifts) |
| Field separations, projective list lifts, Mersenne one-exception optimum & exp. lower bound | Strict separation $A_3(\F_q) > A_3(\Q(\zeta_p))$ ($q \le p^6$, $p \le 5,000$); exact transfer needs $\ell^{b_0/2} \ge 3^{(p - 3)/2} + 1$; short orbits ($p^3 < q < p^4$, $M \in \{3, 6\}$); minimal binary $288p^2 < q < p^3$ (to $q = 2^{232} > 10^{12}p^2$) with both 3-fit pairs ($40A > 29p$, above Johnson) and lifted projective lists of 715 ($> 588p/1000$), 12,870 ($> 529p/1000$), and 24,310 ($> 502p/1000$) fits below Johnson (plus live $p = 257$, $q = 65,536$: 715 fits with 143..161 hits); binary/vectorial lifts at $m = 83$ (32,896 / 1,024 fits); sharp one-exception Mersenne optimum $A_0 = h^2 + h - 2$ for $h(h+1)/2$ fits at $p = 2h^2 - 1$ over any field, attained on $H_p \subset \F_{p+1}$ | Finite list lifts unconditional; Mersenne upper bound over any field and sites; infinite prime families and split-prime asymptotics stay open |
| Deterministic poly-time decoding, exact cyclic solver & $H_{43}$ | Deterministic $\operatorname{poly}(p, b)$ support search down to $20A \ge 13p$ ($1 \le k < p/2$, $C > 1.31 \cdot 10^{28}$; fixed gap via Jeronimo, `arXiv:2609.05870`); exact C++17 + Python cyclic-prefix and locator-pencil solver `cycle.cpp` / `decode.py` ($0 \le k < A \le p \le 512$, $q \le 2^{31} - 1$) tested at $A = \lceil 13p/20 \rceil$ through $p = 59$ split and $p = 61$ chirp-real ($297,006,598$ nodes) plus 3-answer $p = 43$ collisions; `H43.cpp` at $p = 43, k = 21, A = 30$ | Zero list-size promise, no conjugate word, no field involution; order-32 is a complexity theorem; `cycle.cpp` has exponential worst-case prefix bound |

For complementary unconditional effective lower bounds covering every prime $p \ge 5$ with zero intermediate prime gaps ($172 D_{\min} \ge 65p - 70$), see [prime-rs-beyond-johnson v8.0.0](https://github.com/jonashertner/prime-rs-beyond-johnson/releases/tag/v8.0.0).

## Repository Layout

- `paper/main.tex`: Standalone pure-black-ink LaTeX manuscript (102 pages A4, compiles with zero errors and zero warnings under Tectonic).
- `paper/prime-cycle-rs-list-decoding-capacity.pdf`: Compiled blank-metadata, linearized, pure-black-ink PDF.
- `verification/`: Complete v1 + v2 + v3 + v4 + v5 + v6 verification bundle:
  - **23 Lean 4.37.1 modules (`136/136` strictly zero-axiom `[]`, `leanchecker` exit 0):** `Certificates.lean` (36), `Bounds.lean` (11), `Field.lean` (4), `Arithmetic.lean` (9), `Parity43.lean` (2), `Witness.lean` (3), `Strip.lean` (8), `Descent.lean` (5), `Finite4.lean` (3), `Reciprocal.lean` (2), `chirp.lean` (3), `harmonic4.lean` (4), `pad4.lean` (4), `Cycle.lean` (4), `Finite5.lean` (3), `Harmonic5.lean` (4), `Pad5.lean` (2), `Ratio.lean` (2), `Finite6.lean` (4), `Harmonic6.lean` (5), `Pad6.lean` (3), `Result6.lean` (6), and `Witness6.lean` (9).
  - **52 exact-rational Python scripts** (`verify.py`, `verify_v2.py`, `verify_v3.py`, `verify_v4.py`, `verify_v5.py`, `verify_v6.py`, `witness6.py`, `patch6.py`, `third6.py`, `small6.py`, `pad6.py`, `harmonic6.py`, `finite6.py`, `tables_v6.py`, plus all 38 v1..v5 modules; `53` in HexagonMath `anc/` including `verify_hexagon_anc.py`) enforced by AST checks forbidding floating-point literals, complex numbers, true division `/`, `eval`, and `exec`.
  - **8 integer/modular polynomial certificate JSON tables:** `cert7_17.json`, `cert7_19.json`, `cert9_29.json`, `cert9_31.json`, `alt9_31.json`, `cert10_26.json`, `cert10_28.json`, and `patch.json`.
  - **Standalone C++17 complete list-recovery solver:** `cycle.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`, driven by `decode.py` on `examples.jsonl`, `live.py`, and `triple5.py`).
  - **Standalone C++17 half-rate decoder:** `H43.cpp` (compiles cleanly with `-std=c++17 -O3 -Wall -Wextra -Werror -pedantic`, verifies both the $\mathbb{F}_{173}$ and chirp-real $\mathbb{Q}(\zeta_{43})$ runs at $p = 43, k = 21, A = 30$).
  - **Standalone C99 parity scanner:** `parity.c` (compiles cleanly with `-std=c99 -O3 -Wall -Wextra -Werror`, reproduces all 666 rows and 700,600,198 parity profiles of `bounds.csv` byte-for-byte in ~15 seconds).
  - **CSV, JSONL, and reference logs:** `bounds.csv`, `generic.csv`, `overlap.csv`, `totals.csv`, `totals_v3.csv`, `totals_v4.csv`, `totals_v5.csv`, `totals_v6.csv`, `comparisons.csv`, `benchmark.csv`, `extended.csv`, `examples.jsonl`, `axioms.txt` (136 zero-axiom lines), `verification.txt`, `verification_v2.txt`, `verification_v3.txt`, `verification_v4.txt`, `verification_v5.txt`, `verification_v6.txt`, `cycle_v5.txt`, `h43.txt`, `fieldcheck.txt`, `high.txt`, `preamble.txt`, `samples.txt`.
  - **Modular proof notes** (including `witness6.md`, `pad6.md`, `harmonic6.md`, `finite6.md`, plus all v1..v5 notes), portable replay runner `run.sh`, and `SHA256SUMS`.

## Deterministic Reproduction

Requires Python 3.12+ (standard library only), C99 and C++17 compilers (`clang`/`clang++` or `gcc`/`g++`), POSIX shell, and Lean 4.24.0 through 4.37.x with `Std` (plus `leanchecker` and `tectonic` optionally).

```sh
cd verification
sh run.sh --quick     # hashes, 136/136 zero-axiom Lean + leanchecker, cycle.cpp (first 5 rows + 3-answer length-43), H43.cpp, v1..v6 Python controls, 63-prime C99 check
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

All 136 named Lean 4 declarations across the 23 modules report zero axiom dependencies (`[]`) and pass `leanchecker` with exit 0. They certify finite modular Hankel witnesses, abstract kernel implications, symbolic natural-number reductions, cleared-denominator spectral/secant/strip/Wronskian/jet-gap/shear-cancellation/graph-score/branching/order-sum/cyclic-prefix/interpolation/pivot-corank/path-digit/one-exception-Plotkin margins, all 62 gap-8 profiles at $p = 43$, explicit degree-4 and degree-7 polynomial contact/endpoint identities, the 7,653-/7,795-bit Sylvester Bezout elimination, and explicit finite-field, chirp-real, and minimal-binary orbit witnesses. The ergodic, analytic strip, local-logarithm, jet-codimension, external inverse-theorem, algebraic-family, sieve, complexity, and full C++17/C99 proofs remain written mathematics audited alongside exact-rational Python controls and compiled replays. The external harmonic envelope references Manners (`arXiv:1811.00718v2`), Candela and Sisask (`arXiv:1212.3681v2`), and Green and Tao (`arXiv:0709.3562v6`); the arbitrary fixed-gap decoder extension invokes F. G. Jeronimo (`arXiv:2609.05870`, September 2026 / ECCC TR26-169). The deterministic `20A >= 13p` decoder, `cycle.cpp`, `H43.cpp`, the uniform triple-contact witnesses, the corank obstruction, the Manners 3.6.5/5.4.4 repairs, the projective list lifts, the one-exception Mersenne optimum, and the edited $U^k$ cutoff are 100% self-contained.

## License

The manuscript (`paper/`) and modular proof notes are licensed under CC BY 4.0. All Lean 4, Python, JSON certificate, C++17, C99, and shell verification source code (`verification/*.lean`, `verification/*.py`, `verification/*.json`, `verification/cycle.cpp`, `verification/H43.cpp`, `verification/parity.c`, `verification/run.sh`) is licensed under the MIT License. See `LICENSE`.
