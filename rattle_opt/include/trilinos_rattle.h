// SPDX-License-Identifier: LGPL-2.1-or-later
// C ABI header for libtrilinos_rattle.so (0-axiom proved x86-64 Linux Rattle kernels)
// NOTE: Weak copyleft boundary (Sacado SFad<double,8> is LGPL-2.1-or-later).

#ifndef TRILINOS_RATTLE_H
#define TRILINOS_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// ============================================================================
// 1. Sacado SFad<double, 8> SoA multiplication (plane-major dx[k * n + i])
//    o_val[i] = a_val[i] * b_val[i]
//    o_dx[k*n+i] = a_val[i] * b_dx[k*n+i] + a_dx[k*n+i] * b_val[i]
// Precondition: a_val_len == b_val_len == o_val_len = n,
//               a_dx_len == b_dx_len == o_dx_len == 8 * n, non-aliasing.
// ============================================================================
void trilinos_rattle_fad_mul_soa8_base(const double* a_val_ptr, size_t a_val_len,
                                       const double* a_dx_ptr, size_t a_dx_len,
                                       const double* b_val_ptr, size_t b_val_len,
                                       const double* b_dx_ptr, size_t b_dx_len,
                                       double* o_val_ptr, size_t o_val_len,
                                       double* o_dx_ptr, size_t o_dx_len);

void trilinos_rattle_fad_mul_soa8_opt(const double* a_val_ptr, size_t a_val_len,
                                      const double* a_dx_ptr, size_t a_dx_len,
                                      const double* b_val_ptr, size_t b_val_len,
                                      const double* b_dx_ptr, size_t b_dx_len,
                                      double* o_val_ptr, size_t o_val_len,
                                      double* o_dx_ptr, size_t o_dx_len);

// ============================================================================
// 1b. Sacado SFad<double, 8> SoA exponential (plane-major dx[k * n + i])
//     o_val[i] = exp(a_val[i])
//     o_dx[k*n+i] = o_val[i] * a_dx[k*n+i]
// Precondition: a_val_len == o_val_len = n,
//               a_dx_len == o_dx_len == 8 * n, non-aliasing.
// ============================================================================
void trilinos_rattle_fad_exp_soa8_base(const double* a_val_ptr, size_t a_val_len,
                                       const double* a_dx_ptr, size_t a_dx_len,
                                       double* o_val_ptr, size_t o_val_len,
                                       double* o_dx_ptr, size_t o_dx_len);

void trilinos_rattle_fad_exp_soa8_opt(const double* a_val_ptr, size_t a_val_len,
                                      const double* a_dx_ptr, size_t a_dx_len,
                                      double* o_val_ptr, size_t o_val_len,
                                      double* o_dx_ptr, size_t o_dx_len);

// ============================================================================
// 2. Intrepid2 batched 3x3 Jacobian determinant & inverse (row-major J[r*3+c])
// Precondition: j_len == invs_len == 9 * dets_len, non-aliasing.
// ============================================================================
void trilinos_rattle_jac3x3_det_inv_base(const double* j_ptr, size_t j_len,
                                         double* dets_ptr, size_t dets_len,
                                         double* invs_ptr, size_t invs_len);

void trilinos_rattle_jac3x3_det_inv_opt(const double* j_ptr, size_t j_len,
                                        double* dets_ptr, size_t dets_len,
                                        double* invs_ptr, size_t invs_len);

// ============================================================================
// 3. Tpetra MultiVector dot & update/axpby (column-major col * n + row)
// Precondition: x_len == y_len, n * m <= x_len, m <= dots_len (for mv_dot),
//               non-aliasing.
// ============================================================================
void trilinos_rattle_mv_dot_base(const double* x_ptr, size_t x_len,
                                 const double* y_ptr, size_t y_len,
                                 double* dots_ptr, size_t dots_len,
                                 size_t n, size_t m);

void trilinos_rattle_mv_dot_opt(const double* x_ptr, size_t x_len,
                                const double* y_ptr, size_t y_len,
                                double* dots_ptr, size_t dots_len,
                                size_t n, size_t m);

void trilinos_rattle_mv_update_base(double alpha,
                                    const double* x_ptr, size_t x_len,
                                    double beta,
                                    double* y_ptr, size_t y_len,
                                    size_t n, size_t m);

void trilinos_rattle_mv_update_opt(double alpha,
                                   const double* x_ptr, size_t x_len,
                                   double beta,
                                   double* y_ptr, size_t y_len,
                                   size_t n, size_t m);

#ifdef __cplusplus
}
#endif

#endif  // TRILINOS_RATTLE_H
