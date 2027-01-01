# `rustfft` — Pure Blood Arbitrary-Length Fast Fourier Transform Library

<!-- blood-libs:header:start -->
<p align="left"><a href="https://github.com/Blood-Libs/rustfft/actions/workflows/ci.yml"><img src="https://github.com/Blood-Libs/rustfft/actions/workflows/ci.yml/badge.svg" alt="CI"></a> <img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/blood-v0026.svg" alt="Blood v0.0.26"> <img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/caps-empty.svg" alt="caps: []"> <img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/unsafe-zero.svg" alt="0 unsafe"> <img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/wasm-freestanding.svg" alt="wasm32 0 imports"> <img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/license-mit.svg" alt="MIT"> <a href="https://nerdofertas.com/"><img src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/badges/sponsor-nerd-ofertas.svg" alt="sponsor: Nerd Ofertas"></a></p>

> **Install (`Blood v0.0.26`):** `blood pkg add github:Blood-Libs/rustfft@v0.1.0`
> **Docs & Benchmarks:** [blood-libs.github.io/rustfft/](https://blood-libs.github.io/rustfft/) · **Catalog:** [Blood-Libs Catalog](https://github.com/Blood-Libs/.github/blob/main/CATALOG.md) · **All 340 benchmarks:** [Blood-Libs/benchmarks](https://github.com/Blood-Libs/benchmarks) · **Category:** Core, Math & Systems

| Target | Blood `v0.0.26` | Rust `1.101` | Delta |
|---|---:|---:|---|
| Native x86_64 | 4.383 ms | 1.971 ms | Rust 2.22× faster |
| WASM32 `Oz` gz | 35.1 KiB | 117.5 KiB | -70% |
| Native ELF / RSS | 270.8 KiB / 2940 KiB | 1144.3 KiB / 3900 KiB | -76% ELF |
| LLVM Tests | 27/27 passed (1.04s) | N/A | `0 failed` |
<!-- blood-libs:header:end -->

High-performance, zero-allocation **arbitrary-length Complex & Real Fast Fourier Transform** library in pure **Blood `v0.0.26`**, modeled on [`ejmahler/RustFFT`](https://github.com/ejmahler/RustFFT) (`rustfft 6.4.1`, MIT/Apache-2.0).

## Capabilities & Architecture

- **Arbitrary Length Support (`N >= 0`, `f64` and `f32`):**
  - `Complex64` (`f64`) and `Complex32` (`f32`) with `new`, `zero`, `one`, `i`, `from_polar`, `add`, `sub`, `mul`, `neg`, `conj`, `scale`, `norm_sqr`, `norm`, and precision conversions.
  - `FftDirection.Forward` (`exp(-2*pi*i*k*n/N)`) and `FftDirection.Inverse` (`exp(+2*pi*i*k*n/N)`), unnormalized so `IFFT(FFT(x)) == N * x` (exact `rustfft 6.4.1` convention).
- **Precomputed Caching Planner (`FftPlanner` / `FftPlanner32`):**
  - Caches factorization plans, permutation tables, and blocked SoA twiddle tables per `(len, direction)`.
  - All trigonometric `sin_cos` calls happen strictly at plan time; repeated transforms perform **zero trig calls** and **zero heap allocations**.
- **Complete Algorithm Suite:**
  - **Unrolled Small Butterflies (`N = 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 24, 32`):** exact compile-time IEEE-754 constants, Good-Thomas `2x3`/`3x4`/`3x8` (zero extra twiddles), and split-radix `16`/`32`.
  - **SIMD Radix-4 (`2^k` and `3 * 2^k`):** precomputed base-4 digit-reversal permutation + 4-wide `std.simd.f64x4` / `std.simd.f32x4` butterflies with fused final-stage writeback (zero trailing copy).
  - **SIMD Mixed-Radix `RadixN` (`2^a * 3^b * 5^c * 7^d`):** 4-wide SIMD cross-FFT stages for radices `2, 3, 4, 5, 6, 7` covering smooth sizes (`48, 100, 192, 360, 480, 720, 1000, 1440, 1536, 3072, 4800, ...`).
  - **Rader's Algorithm:** prime lengths `p` where `p - 1` is 7-smooth (`17, 31, 97, 127, 257, 1009, ...`) via precomputed primitive-root permutation tables.
  - **Bluestein's Chirp-Z Algorithm:** arbitrary primes and non-smooth sizes (`67, 509, 1021, ...`) via precomputed `2^k` / `3 * 2^k` convolution (`M >= 2N - 1`).
  - **Good-Thomas Prime-Factor & 6-Step Mixed-Radix:** arbitrary composites with large prime factors (`34, 51, 194, 1234, ...`).
  - **Direct DFT (`FftPlan.new_dft`):** exact O(N^2) reference plan.
- **Zero-Allocation Processing & `RealFft`:**
  - `process_with_scratch`, `try_process_with_scratch`, `process_outofplace_with_scratch`, `process_immutable_with_scratch`, `process_batch_with_scratch`, and allocating convenience `process`.
  - Exact `get_inplace_scratch_len()`, `get_outofplace_scratch_len()`, and `get_immutable_scratch_len()`.
  - `RealFft` / `RealFftInverse` (`f64`) and `RealFft32` / `RealFftInverse32` (`f32`) real-to-complex / complex-to-real helpers using the half-length complex packing trick for even sizes and general odd-length fallback.
  - Hot paths proven at **0 heap allocations** under `@budget(max_heap_allocs: 0)`.

## Installation

Add `rustfft` to your `package.blood`:

```blood
Package {
    name: "my_app"
    src: "."
    deps: [
        Dep {
            name: "rustfft"
            git: "https://github.com/Blood-Libs/rustfft"
            tag: "v0.1.0"
            caps: []
        }
    ]
}
```

Or via the CLI:

```sh
blood pkg add github:Blood-Libs/rustfft@v0.1.0 --name rustfft
```

## Usage Examples

### Reusable Zero-Allocation FFT (`FftPlanner` + `process_with_scratch`)

```blood
namespace example

pub fn spectrum_1024(mut signal: [rustfft.Complex64]) {
    let planner: rustfft.FftPlanner = rustfft.FftPlanner.new()
    let fft: rustfft.FftPlan = planner.plan_fft_forward(1024u64)

    // Allocate scratch once; reuse across any number of frames with 0 heap allocs
    let scratch: Vec<rustfft.Complex64> = Vec.filled<rustfft.Complex64>(
        fft.get_inplace_scratch_len(),
        rustfft.Complex64.zero(),
    )
    let sv: [rustfft.Complex64] = scratch.slice_mut(0u64, scratch.len())
    fft.process_with_scratch(mut signal, mut sv)
}
```

### Forward & Inverse Round-Trip (Arbitrary Prime or Composite Size)

```blood
namespace example

pub fn roundtrip_prime_257(mut buf: [rustfft.Complex64]) {
    let planner: rustfft.FftPlanner = rustfft.FftPlanner.new()
    let fwd: rustfft.FftPlan = planner.plan_fft_forward(257u64)
    let inv: rustfft.FftPlan = planner.plan_fft_inverse(257u64)

    let scr_len: u64 = std.num.max(fwd.get_inplace_scratch_len(), inv.get_inplace_scratch_len())
    let scratch: Vec<rustfft.Complex64> = Vec.filled<rustfft.Complex64>(scr_len, rustfft.Complex64.zero())
    let sv: [rustfft.Complex64] = scratch.slice_mut(0u64, scr_len)

    fwd.process_with_scratch(mut buf, mut sv)
    inv.process_with_scratch(mut buf, mut sv)

    // Unnormalized convention: scale by 1/N to recover original signal
    let inv_n: f64 = 1.0f64 / 257.0f64
    let i: u64 = 0u64
    while i < buf.len() {
        buf[i] = buf[i].scale(inv_n)
        i += 1u64
    }
}
```

### Real-to-Complex FFT (`RealFft` / `RealFftInverse`)

```blood
namespace example

pub fn real_spectrum(samples: [f64]) -> Vec<rustfft.Complex64> fails { rustfft.FftError } {
    let rfft: rustfft.RealFft = rustfft.RealFft.new(samples.len())
    rfft.process(samples)?
}
```

## Parity Matrix vs `rustfft 6.4.1`

| Feature | `rustfft 6.4.1` (Rust) | `rustfft 0.1.0` (Blood) | Notes |
|---|---|---|---|
| Complex `f64` & `f32` transforms | `Complex<f64>` / `Complex<f32>` | `Complex64` / `Complex32` | Exact unnormalized convention (`IFFT(FFT(x)) == N * x`) |
| Caching `FftPlanner` | `FftPlanner<T>` | `FftPlanner` / `FftPlanner32` | Caches plans by `(len, direction)` |
| Small unrolled butterflies | `N = 1..32` | `N = 1..9, 12, 16, 24, 32` | Exact compile-time constants; primes 11..31 use Rader/Bluestein |
| Power-of-two Radix-4 | `Radix4` + AVX/SSE/NEON/WASM | `Radix4` + portable `f64x4`/`f32x4` SIMD | Zero-copy final stage writeback, 0 `unsafe` |
| Smooth mixed-radix `2^a 3^b 5^c 7^d` | `RadixN` | `RadixN` (SIMD radices `2, 3, 4, 5, 6, 7`) | Precomputed permutation & blocked SoA twiddles |
| Coprime & general composites | `GoodThomasAlgorithm` / `MixedRadix` | `GoodThomas` / `MixedRadix` | Arbitrary factorizations |
| Arbitrary prime sizes | `RadersAlgorithm` / `BluesteinsAlgorithm` | `Rader` / `Bluestein` | Precomputed permutation & chirp convolution tables |
| In-place, OOP, immutable, batch | Yes | Yes + `try_process_with_scratch` | All `*_with_scratch` proven `@budget(max_heap_allocs: 0)` |
| Real-to-complex helper | Separate `realfft` crate | Built-in `RealFft` / `RealFftInverse` (`f64` & `f32`) | Half-length packing for even `N`, full complex for odd `N` |
| Freestanding `wasm32-unknown-unknown` | Yes (`0` host imports) | Yes (`caps: []`, `0 unsafe`, `0` host imports) | Portable Blood `std.simd` vectorizes to WASM SIMD128 |

## Known Limitations

- **Portable SIMD instead of hand-written x86 AVX/SSE inline intrinsics:** Uses Blood's portable `std.simd.f64x4` and `std.simd.f32x4` (compiled by LLVM to AVX2 on x86-64-v3, NEON on AArch64, and SIMD128 on WebAssembly) rather than target-specific `unsafe` assembly/intrinsics.
- **Standalone small prime butterflies (`11, 13, 17, 19, 23, 29, 31`):** Handled via Rader's and Bluestein's algorithms with precomputed permutation/chirp tables rather than dedicated straight-line prime butterfly codegen.
- **Thread-local / shared `Arc<dyn Fft>` handles:** `FftPlan` is an owned value struct (borrowing cleanly by read reference in `process_with_scratch`); `FftPlanner.plan_fft` clones cached plans on cache hits.

<!-- blood-libs:benchmarks:start -->
## Benchmarks (Blood `v0.0.26` / pkg `v0.1.0` vs Rust `1.101`)

Measured on Linux x86_64 (AMD Ryzen 9 9950X3D, Ubuntu 24.04 Docker, Clang 18.1.3, LLD/`wasm-ld` 18.1.3, `rustc 1.101.0`, Node.js v22.24.0 V8, `wasm-opt` 108, `gzip -9 -n`) against `rustfft` 6.4.1 using identical fixtures, identical FNV-1a 64-bit output checksums (`1172484103858415926`), ABBA interleaving, and `5×` liveness gates. Full harness and all 330 libraries: [`Blood-Libs/benchmarks`](https://github.com/Blood-Libs/benchmarks).

**Workload:** Benchmark Workload — `329-rustfft` (`rustfft` vs `rustfft 6.4.1`)

| Metric | Blood `v0.0.26` (`0 unsafe`) | Rust `1.101` (`lto=fat`) | Comparison |
|---|---:|---:|---|
| **Native x86_64 speed** (median, 15 ABBA) | 4.383 ms/call | 1.971 ms/call | Rust 2.22× faster |
| **Native Peak RSS** (`/usr/bin/time -v`) | 2940 KiB | 3900 KiB | -25% |
| **Native ELF binary** (stripped release) | 270.8 KiB | 1144.3 KiB | -76% |
| **Release build time** (cold) | 2.4s | 13.6s | 5.7× faster Blood build |
| **WASM32 speed** (Node V8, 0 host imports) | 8.224 ms/call | 4.532 ms/call | Rust 1.81× faster |
| **WASM32 `speed` size** (raw / `gzip -9 -n`) | 130.1 KiB / **47.3 KiB** | 418.8 KiB / 134.1 KiB | -65% gzip |
| **WASM32 `size + wasm-opt -Oz`** (raw / gz) | 81.2 KiB / **35.1 KiB** | 343.9 KiB / 117.5 KiB | -70% gzip |
| **Native LLVM test suite** (`--engine native`) | `ok listed=0 picked=27 executed=27 passed=27 failed=0 skipped=0 refused=0` (1.04s) | — | 0 failed, 0 refused |

> **Honest note:** Rust leads **2.22×** natively (`4.383 ms` vs `1.971 ms`) and Rust leads **1.81×** in WASM32 (-70% `Oz` gz), with `0 unsafe`, `caps: []`, -76% native ELF, and -25% Peak RSS.
<!-- blood-libs:benchmarks:end -->

<!-- blood-libs:sponsor:start -->
## Sponsor

<p align="center">
  <a href="https://nerdofertas.com/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/sponsor-strip-dark.svg">
      <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/sponsor-strip-light.svg">
      <img alt="Maintained and sponsored by Nerd Ofertas (nerdofertas.com)" src="https://raw.githubusercontent.com/Blood-Libs/.github/main/assets/sponsor-strip-light.svg" width="100%">
    </picture>
  </a>
</p>

Maintained and sponsored by [Nerd Ofertas](https://nerdofertas.com/).
<!-- blood-libs:sponsor:end -->

## Credits & License

Licensed under the **MIT License** (see [`LICENSE`](LICENSE)). Upstream attribution and references are documented in [`NOTICE.md`](NOTICE.md).
