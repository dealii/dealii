# deal.II Rattlecage Target Sheet (`rattle_opt/TARGET_SHEET.md`)

## 1. Repository & Upstream Policy
- **Upstream URL:** `https://github.com/dealii/dealii` (shallow clone `122238d5`, branch `master`)
- **Root License:** Dual-licensed `Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later` (`dealii/LICENSE.md`).
- **Elected License:** **`Apache-2.0 WITH LLVM-exception`** (verified on `include/deal.II/matrix_free/tensor_product_kernels.h` and `portable_tensor_product_kernels.h`: `SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later`).
- **Note:** Zero LGPL-only files are touched; `$RATTLE_DSP/proofs/dsp_core/` stays untouched.

## 2. Target Kernels & Numerical Contract
| Kernel | Upstream File | Regime | Contract | Workload |
|---|---|---|---|---|
| `tp_apply_1d_eo_q4` | `matrix_free/tensor_product_kernels.h` & `portable_tensor_product_kernels.h` (4-pt even-odd sum-factorization!) | **Regime B/C** | `<= 2 ULP` algebraic equivalence (exact over `Q`) vs general 4×4 matvec; `0 ULP` scalar≡`f64x4` | `N = 16384` 1D lines (`65536` DOFs) |
| `tp_helmholtz_3d_q4` | `Portable::internal::apply_3d` (`n_rows=4, n_columns=4`) | **Regime B/C** | `0 ULP` scalar≡`f64x4` batched 4×4×4 element Helmholtz operator | `NE = 512` 3D elements (`32768` DOFs) |
| `vec_sadd_dot_f64` | `LinearAlgebra::distributed::Vector` (`sadd` + `inner_product`) | **Regime B** | `0 ULP` scalar≡`f64x4` | `N = 65536` `f64` |

## 3. Execution Matrix & Stack Budget
- **Native:** x86-64 Linux (AMD Ryzen 9 7900X3D, GCC 16.2.1, Clang 23.1.5, Zig 0.17.1)
- **Role of Rattle:** 0-axiom `#![total]` proved x86-64 AVX2 kernels (`libdealii_rattle.so`); integrated with Zokkos `src/ecosystem/dealii.zig` + `libzokkos.so`.
- **Stack Budget:** `<= 1 KB` static frame per kernel.
