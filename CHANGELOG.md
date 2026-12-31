# Changelog

All notable changes to `rustfft` (`Blood-Libs/rustfft`) are documented here.

## [0.1.0] - 2026-12-31

### Added
- **Core Complex Types & Number Theory (`types.blood`):**
  `Complex64`, `Complex32`, `FftDirection` (`Forward`, `Inverse`), `PlanAlgorithm`,
  `FftError`, exact twiddle generators (`compute_twiddle64`, `compute_twiddle32`,
  `rotate_90_64`, `rotate_90_32`), deterministic Miller-Rabin `is_prime_u64`,
  `primitive_root`, `gcd_u64`, `extended_gcd_i64`, `mod_inverse_u64`,
  `is_7_smooth`, `factor_balanced_pair`, `reverse_remainders`, and
  `bluestein_inner_len`.
- **Unrolled Small Butterflies (`butterflies64.blood`, `butterflies32.blood`):**
  Fully unrolled `f64` and `f32` butterflies for `N = 1, 2, 3, 4, 5, 6, 7, 8, 9,
  12, 16, 24, 32` using exact compile-time IEEE-754 trigonometric constants
  (Good-Thomas `2x3`/`3x4`/`3x8` and split-radix `16`/`32`).
- **Complex FFT Planners & Engines (`fft64.blood`, `fft32.blood`):**
  - `FftPlanner` / `FftPlan` (`f64`) and `FftPlanner32` / `FftPlan32` (`f32`)
    with `(len, direction)` plan caching.
  - Portable 4-wide `std.simd.f64x4` and `std.simd.f32x4` Radix-4 and mixed-radix
    `RadixN` (`2, 3, 4, 5, 6, 7`) stages backed by precomputed blocked-by-4 SoA
    twiddle tables and digit-reversal permutation tables with zero final memcpy
    on Radix-4 stages.
  - Rader's prime algorithm (`p - 1` 7-smooth), Bluestein's chirp-z algorithm
    (arbitrary lengths), Good-Thomas prime-factor algorithm, 6-step Mixed-Radix,
    and direct O(N^2) DFT.
  - Complete processing API: `process_with_scratch`, `try_process_with_scratch`,
    `process_outofplace_with_scratch`, `process_immutable_with_scratch`,
    `process_batch_with_scratch`, `process`, and exact scratch length queries.
- **Real-to-Complex & Complex-to-Real (`realfft.blood`):**
  `RealFft`, `RealFftInverse`, `RealFft32`, and `RealFftInverse32` using
  half-length complex packing for even sizes and general odd-length support
  with zero-allocation `process_with_scratch`.
- **Verification Suite (`accuracy_tests.blood`, `math_properties_tests.blood`,
  `budget_property_tests.blood`):**
  27 test targets verifying exact O(N^2) DFT oracle agreement across `1..=64`,
  powers of two (`128..=4096`), smooth mixed-radix (`96..=4800`), primes
  (`17..=1021`), large-prime composites, Parseval's theorem, linearity,
  round-trip scaling, impulse/DC/sinusoid spikes, `RealFft` parity,
  `@budget(max_heap_allocs: 0)` zero-allocation proofs across all algorithm
  classes, and 4 `std.Tape` property/fuzz suites.
