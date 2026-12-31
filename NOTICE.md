# NOTICE

`rustfft` (`Blood-Libs/rustfft`) is an independent, clean-room pure Blood
implementation of arbitrary-length forward and inverse Complex & Real Fast
Fourier Transforms (`Complex64` / `Complex32`, `FftPlanner`, `FftPlan`,
unrolled butterflies, SIMD Radix-4 / mixed-radix `RadixN`, Good-Thomas,
6-step Mixed-Radix, Rader's prime algorithm, Bluestein's chirp-z algorithm,
and `RealFft`).

## Upstream Reference Studied

- **Project:** `ejmahler/RustFFT` — crate `rustfft` `6.4.1` (46.9M+ downloads on crates.io)
  - **Repository:** <https://github.com/ejmahler/RustFFT>
  - **Crates.io `rustfft 6.4.1` VCS SHA (`.cargo_vcs_info.json`):** `4758ab0dd6f256c50ac8987c75c9cb96152dc2ca`
  - **Original Authors / Copyright:** Allen Welkie, Elliott Mahler
  - **Original License:** Dual-licensed under MIT OR Apache-2.0

## Algorithms & Conventions Implemented

- **Normalization & Sign Convention:** Unnormalized DFT matching `rustfft 6.4.1`:
  - `Forward`: `X[k] = sum_{n=0}^{N-1} x[n] * exp(-2*pi*i*k*n / N)`
  - `Inverse`: `X[k] = sum_{n=0}^{N-1} x[n] * exp(+2*pi*i*k*n / N)`
  - `IFFT(FFT(x)) == N * x`.
- **Small Butterflies (`butterflies64.blood`, `butterflies32.blood`):**
  Fully unrolled kernels for `N = 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 24, 32`
  with exact compile-time IEEE-754 trigonometric constants (Good-Thomas 2x3,
  3x4, 3x8 and split-radix 16, 32).
- **Power-of-Two & Smooth Composite FFTs (`fft64.blood`, `fft32.blood`):**
  Precomputed blocked-by-4 SoA twiddle tables (`tw_re` / `tw_im`) and
  precomputed digit-reversal permutation tables feeding portable 4-wide
  `std.simd.f64x4` / `std.simd.f32x4` Radix-4 and `RadixN` (`2, 3, 4, 5, 6, 7`)
  cross-FFT stages with zero final buffer copy on Radix-4 stages.
- **Arbitrary Primes & General Composites (`fft64.blood`, `fft32.blood`):**
  - **Rader's Algorithm:** Converts prime `p` (where `p - 1` is 7-smooth) to
    cyclic convolution of length `p - 1` using precomputed primitive-root
    input/output permutation tables.
  - **Bluestein's Chirp-Z Algorithm:** Converts any arbitrary length `N` to
    power-of-two / `3 * 2^k` linear convolution of length `M >= 2N - 1`.
  - **Good-Thomas & 6-Step Mixed-Radix:** Handles arbitrary composite sizes
    with large prime factors (`2 * 97`, `3 * 17`, `2 * 617`, etc.).
- **Real-to-Complex & Complex-to-Real (`realfft.blood`):**
  `RealFft` / `RealFftInverse` (`f64`) and `RealFft32` / `RealFftInverse32`
  (`f32`) using the half-length complex packing trick for even sizes and
  general odd-length complex evaluation with zero-allocation `process_with_scratch`.

This repository contains no code copied verbatim from any upstream Rust or C
source; all Blood source files are original implementations written in Blood
`v0.0.26` and licensed under the MIT License (see `LICENSE`).
