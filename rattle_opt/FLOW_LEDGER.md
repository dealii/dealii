# deal.II Rattlecage Flow Ledger (`rattle_opt/FLOW_LEDGER.md`)

- **Upstream:** `dealii/dealii` (`122238d5`, `Apache-2.0 WITH LLVM-exception`, permissive)
- **Host:** AMD Ryzen 9 7900X3D (Zen 4, AVX-512), GCC 16.2.1, Rattle + AnTT
- **Proved Crate:** `//dealii_kernels:dealii_kernels` (`#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates** vs `@rattle_dsp_proofs//dsp_core` via `dup_scan.py --min 2`, **0 `ud2`** across all **8** exported `dealii_rattle_*` C ABI symbols and all `38` disassembled `dealii_rattle_*` / `dealii_kernels::*` / `dealii_bridge::*` bodies; `2157` `%ymm` refs (`2115` in crate/bridge syms), `736` FMA insns; `512 B` in-place scratch buffer for 3D Q3 sum-factorization)
- **`dsp_core` Deduplication:** Reuses `Rattle.dsp_core.specs.Lanes.zero64`, `Rattle.dsp_core.specs.Dot.dot4_fma64`, `Rattle.dsp_core.specs.Lemmas.SimdLanes64.elem_lane_f64`, and `dsp_core::{add64, sub64, mul64, dot4_fma64, dot4_fma_f64x4, load_f64x4}` (`dup_scan.py --min 2 --extra "$PWD"` reports **0 `DUPLICATE`** lines).
- **Exact `ℚ` Algebraic Theorems (0 axioms via `ring`):**
  - `tp1d_evenodd_eq_general_q`: for every centrosymmetric 4×4 matrix `S` (`S (3 - q) (3 - i) ≡ S q i`), every `x : ℕ → ℚ`, and every `q < 4`, the 8-multiply even-odd contraction equals the general 16-multiply contraction (`tp1d_evenodd_q S x q ≡ tp1d_general_q S x q`).
  - `centrosym_transpose_q`: centrosymmetry is preserved under matrix transpose (`S^T`), justifying the transpose passes in `tp_mass_3d_evenodd_q4_opt`.
- **Regime C `ℝ` Forward Error Bounds (`Near`/`Estimate`, 0 axioms):**
  - `dot4_fma64_near`: `Near (whole 4 * (s * t)) (whole 10 * ulp binary64 * (s * t))` for 1 `mul` + 3 FMAs (`dot4_fma64`) via `Estimate.{add_product, mul, given, check}` + `linear`.
  - `sadd_elem_near`: `Near (s_a * s_d + s_b * s_s) (whole 2 * ulp binary64 * (s_a * s_d + s_b * s_s))` for `sadd_elem_spec` (`a * d + b * s`) via `Estimate.{add, mul, given, check}` + `linear`.
- **Planted-Bug Rejections (RED → GREEN):**
  - Wave 1 (`sadd_f64x4`): operator mutation (`va * vd + vb * vs` -> `va * vd - vb * vs`) rejected RED by `bazel test //dealii_kernels:all` and restored cleanly.
  - Wave 2 (`dot4_fma64_near`): tightened Regime C error coefficient (`whole 10` -> `whole 9`) rejected RED by `bazel test //dealii_kernels:all` with `NotByTheseFacts`, reverted to `whole 10`, and verified GREEN.

## Pinned CPU-0 Multi-Arm Benchmark (25 rounds, lower is better)

| Kernel | Workload | Shipped C++ (`gen_oracle`, `-O3 -march=znver4`) | Rattle-Base FFI | Rattle-Opt FFI (`libdealii_rattle.so`) | Parity |
|---|---|---:|---:|---:|---|
| `tp_1d_q4` | `N = 16384` lines | 1.2230 ns/line | 2.089 ns/line | **1.049 ns/line** (**1.17×** vs C++, **1.99×** vs base) | **0 ULP** `base≡opt`; `2.220e-16` max_rel vs ref (`fnv=c3a99696d8b0b533`) |
| `tp_1d_evenodd_q4` | `N = 16384` lines | 1.2230 ns/line | 2.089 ns/line | **1.289 ns/line** (0.95× vs C++, 0.81× vs gen opt, **1.62×** vs base) | `3.331e-16` max_abs & max_rel vs ref (`< 1e-14`, `fnv=4b8f465b89966d86`) |
| `tp_mass_3d_q4` | `NE = 512` elements | 105.86 ns/el | 186.348 ns/el | **90.719 ns/el** (**1.17×** vs C++, **2.05×** vs base) | **0 ULP** `base≡opt`; `4.276e-16` max_rel vs ref (`fnv=990552bc6a5244d9`) |
| `tp_mass_3d_evenodd_q4` | `NE = 512` elements | 105.86 ns/el | 186.348 ns/el | **65.455 ns/el** (**1.62×** vs C++, **1.39×** vs gen opt, **2.85×** vs base) | `6.661e-16` max_abs & max_rel vs ref (`< 1e-14`, `fnv=3ac4bda72caee2a2`) |
| `sadd_dot_f64` | `N = 65536` elems | 0.7815 ns/e | 0.788 ns/e | **0.220 ns/e** (**3.55×** vs C++, **3.58×** vs base) | **0 ULP** dst (`base≡opt≡ref`); `0.000e+00` rel dot (`27406.4457208053`) |
