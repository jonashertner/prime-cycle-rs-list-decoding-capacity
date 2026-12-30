# Verification Suite (v7.0.0)

Unified deterministic verification bundle combining all v1 through v7 exact-rational Python controls, the eleven integer/modular polynomial certificate JSON tables (`cert7_17.json`, `cert7_19.json`, `cert9_29.json`, `cert9_31.json`, `alt9_31.json`, `cert10_26.json`, `cert10_28.json`, `patch.json`, `dual14.json`, `dual16.json`, `dual26.json`), the standalone C++17 complete list-recovery solver (`cycle.cpp`), the standalone C++17 half-rate decoder (`H43.cpp`), the standalone C99 parity scanner (`parity.c`), and all 228 strictly zero-axiom Lean 4.37.1 kernel declarations across 29 modules (`Certificates.lean`, `Bounds.lean`, `Field.lean`, `Arithmetic.lean`, `Parity43.lean`, `Witness.lean`, `Strip.lean`, `Descent.lean`, `Finite4.lean`, `Reciprocal.lean`, `chirp.lean`, `harmonic4.lean`, `pad4.lean`, `Cycle.lean`, `Finite5.lean`, `Harmonic5.lean`, `Pad5.lean`, `Ratio.lean`, `Finite6.lean`, `Harmonic6.lean`, `Pad6.lean`, `Result6.lean`, `Witness6.lean`, `Field7.lean`, `Jet7.lean`, `Rate7.lean`, `Endpoint7.lean`, `Rows.lean`, `Packed7.lean`).

## Quick, Extended, and Full Replay

```sh
sh run.sh --quick     # hashes, 228/228 zero-axiom Lean + leanchecker, corrupt-row rejection, cycle.cpp (first 5 benchmarks + 3-answer length-43 controls), H43.cpp, v1..v7 Python controls, 63-prime C99 check
sh run.sh --extended  # quick replay plus p=59 split and p=61 chirp-real cycle.cpp counter verification against extended.csv
sh run.sh             # full replay including all 666 primes (700,600,198 parity profiles) in C99
```

All modes accept Lean 4.24.0 through 4.37.x, verify all `SHA256SUMS` digests, and end with `EXACT_DIFF_ZERO`.
