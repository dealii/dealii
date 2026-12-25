// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// C ABI header for libdealii_rattle.so (0-axiom proved x86-64 Linux Rattle kernels)

#ifndef DEALII_RATTLE_H
#define DEALII_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// ============================================================================
// 1D Q3 (4x4) tensor product contraction (matches Portable::internal::apply_1d)
// Precondition: s_len >= 16, inp_len == out_len, n_lines * 4 <= inp_len, non-aliasing.
// ============================================================================
void dealii_rattle_tp_1d_q4_base(const double* s_ptr, size_t s_len,
                                 const double* inp_ptr, size_t inp_len,
                                 double* out_ptr, size_t out_len,
                                 size_t n_lines);

void dealii_rattle_tp_1d_q4_opt(const double* s_ptr, size_t s_len,
                                const double* inp_ptr, size_t inp_len,
                                double* out_ptr, size_t out_len,
                                size_t n_lines);

// Centrosymmetric even-odd 1D Q3 (4x4) contraction (8 muls/line; S[3-q,3-i] == S[q,i]).
void dealii_rattle_tp_1d_evenodd_q4_opt(const double* s_ptr, size_t s_len,
                                        const double* inp_ptr, size_t inp_len,
                                        double* out_ptr, size_t out_len,
                                        size_t n_lines);

// ============================================================================
// 3D Q3 (4x4x4) sum-factorized mass operator (matches Portable::internal::apply_3d)
// Precondition: s_len >= 16, jxw_len == inp_len == out_len, n_elem * 64 <= inp_len,
//               non-aliasing.
// ============================================================================
void dealii_rattle_tp_mass_3d_q4_base(const double* s_ptr, size_t s_len,
                                      const double* jxw_ptr, size_t jxw_len,
                                      const double* inp_ptr, size_t inp_len,
                                      double* out_ptr, size_t out_len,
                                      size_t n_elem);

void dealii_rattle_tp_mass_3d_q4_opt(const double* s_ptr, size_t s_len,
                                     const double* jxw_ptr, size_t jxw_len,
                                     const double* inp_ptr, size_t inp_len,
                                     double* out_ptr, size_t out_len,
                                     size_t n_elem);

// Centrosymmetric even-odd 3D Q3 (4x4x4) sum-factorized mass operator (S[3-q,3-i] == S[q,i]).
void dealii_rattle_tp_mass_3d_evenodd_q4_opt(const double* s_ptr, size_t s_len,
                                             const double* jxw_ptr, size_t jxw_len,
                                             const double* inp_ptr, size_t inp_len,
                                             double* out_ptr, size_t out_len,
                                             size_t n_elem);

// ============================================================================
// Fused vector sadd + dot:
//   dst[i] = a * dst[i] + b * src[i]; returns sum_i dst[i] * src[i].
// Precondition: dst_len == src_len, non-aliasing.
// ============================================================================
double dealii_rattle_sadd_dot_f64_base(double* dst_ptr, size_t dst_len,
                                       double a, double b,
                                       const double* src_ptr, size_t src_len);

double dealii_rattle_sadd_dot_f64_opt(double* dst_ptr, size_t dst_len,
                                      double a, double b,
                                      const double* src_ptr, size_t src_len);

#ifdef __cplusplus
}
#endif

#endif  // DEALII_RATTLE_H
