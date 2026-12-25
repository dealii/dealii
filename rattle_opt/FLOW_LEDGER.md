# deal.II Rattlecage Flow Ledger (`rattle_opt/FLOW_LEDGER.md`)

- **Upstream:** `dealii/dealii` (`122238d5`, `Apache-2.0 WITH LLVM-exception`, permissive)
- **Host:** AMD Ryzen 9 7900X3D (Zen 4, AVX-512), GCC 16.2.1, Rattle + AnTT
- **Proved Crate:** `//dealii_kernels:dealii_kernels` (`#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates** vs `dsp_core`, **0 `ud2`** across all 6 exported `dealii_rattle_*` symbols and all `dealii_kernels::*` / `dealii_bridge::*` bodies; `1123` `%ymm` refs (`1081` in crate/bridge syms), `560` FMA insns; `512 B` in-place scratch buffer for 3D Q3 sum-factorization)
- **Planted-Bug Rejection:** `sadd_f64x4` operator mutation (`va * vd + vb * vs` -> `va * vd - vb * vs`) rejected RED by `bazel test //dealii_kernels:all` and restored cleanly.

## Pinned CPU-0 Multi-Arm Benchmark (25 rounds, lower is better)

| Kernel | Workload | Shipped C++ (`gen_oracle`, `-O3 -march=znver4`) | Rattle-Base FFI | Rattle-Opt FFI (`libdealii_rattle.so`) | Parity |
|---|---|---:|---:|---:|---|
| `tp_1d_q4` | `N = 16384` lines | 1.2230 ns/line | 2.215 ns/line | **1.041 ns/line** (**1.17×** vs C++, **2.13×** vs base) | **0 ULP** `base≡opt`; `2.220e-16` max_rel vs ref |
| `tp_mass_3d_q4` | `NE = 512` elements | 105.86 ns/el | 196.014 ns/el | **104.104 ns/el** (**1.02×** vs C++, **1.88×** vs base) | **0 ULP** `base≡opt`; `4.276e-16` max_rel vs ref |
| `sadd_dot_f64` | `N = 65536` elems | 0.7815 ns/e | 0.779 ns/e | **0.232 ns/e** (**3.37×** vs C++, **3.36×** vs base) | **0 ULP** dst (`base≡opt≡ref`); `0.000e+00` rel dot (`27406.4457208053`) |
