// clang-format off
// @HEADER
// *****************************************************************************
//                            Tacho package
//
// Copyright 2022 NTESS and the Tacho contributors.
// SPDX-License-Identifier: BSD-2-Clause
// *****************************************************************************
// @HEADER
// clang-format on
#ifndef __TACHO_TEAMFUNCTOR_FACTORIZE_CHOL_HPP__
#define __TACHO_TEAMFUNCTOR_FACTORIZE_CHOL_HPP__

/// \file Tacho_TeamFunctor_FactorizeChol.hpp
/// \author Kyungjoo Kim (kyukim@sandia.gov)

#include "Tacho_Util.hpp"

#include "Tacho_SupernodeInfo.hpp"

namespace Tacho {

template <typename SupernodeInfoType> struct TeamFunctor_FactorizeChol {
public:
  typedef Kokkos::pair<ordinal_type, ordinal_type> range_type;

  typedef SupernodeInfoType supernode_info_type;
  typedef typename supernode_info_type::supernode_type supernode_type;

  typedef typename supernode_info_type::ordinal_type_array ordinal_type_array;
  typedef typename supernode_info_type::size_type_array size_type_array;

  typedef typename supernode_info_type::value_type value_type;
  typedef typename supernode_info_type::value_type_array value_type_array;
  typedef typename supernode_info_type::value_type_matrix value_type_matrix;

  using arith_traits = ArithTraits<value_type>;
  using mag_type = typename arith_traits::mag_type;

private:
  supernode_info_type _info;
  ordinal_type_array _compute_mode, _level_sids;
  ordinal_type _pbeg, _pend;
  ordinal_type _m;

  size_type_array _buf_ptr;
  value_type_array _buf;

  bool _ldl;
  mag_type _tol;
  size_t _backup_size = 0; // entries of level-1 team scratch reserved for pivot_backup
  int *_rval;

public:
  KOKKOS_INLINE_FUNCTION
  TeamFunctor_FactorizeChol() = delete;

  KOKKOS_INLINE_FUNCTION
  TeamFunctor_FactorizeChol(const supernode_info_type &info, const ordinal_type_array &compute_mode,
                            const ordinal_type_array &level_sids, const value_type_array buf, int *rval)
      : _info(info), _compute_mode(compute_mode), _level_sids(level_sids), _buf(buf), _ldl(false), _tol(0.0), _rval(rval) {}

  inline void setGlobalSize(const ordinal_type m) {
    _m = m;
  }

  inline void setRange(const ordinal_type pbeg, const ordinal_type pend) {
    _pbeg = pbeg;
    _pend = pend;
  }

  inline void setBufferPtr(const size_type_array &buf_ptr) { _buf_ptr = buf_ptr; }
  inline void setDiagPertubationTol(const mag_type tol) { _tol = tol; }
  inline void setIndefiniteFactorization(const bool ldl) { _ldl = ldl; }

  inline void setPivotBackupSize(const size_t n) { _backup_size = n; }

  /// Backup workspace for the host LAPACK-first pivot retry, from the level-1 team scratch that the
  /// level-set tools size for the largest team-path block when tol > 0. Empty on device.
  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION UnmanagedViewType<value_type_array> pivot_backup(const MemberType &member,
                                                                            const size_t n) const {
    static constexpr bool runOnHost = run_tacho_on_host_v<typename value_type_matrix::execution_space>;
    if constexpr (runOnHost) {
      TACHO_TEST_FOR_ABORT(n > _backup_size, "pivot backup exceeds the team scratch reserved by the level-set tools");
      Kokkos::View<value_type *, typename MemberType::scratch_memory_space, Kokkos::MemoryUnmanaged> W(
          member.team_scratch(1), n);
      return UnmanagedViewType<value_type_array>(W.data(), n);
    } else {
      return UnmanagedViewType<value_type_array>();
    }
  }

  ///
  /// Main Non-pivot LDL functions
  ///
  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_ldl_var0(MemberType &member, const supernode_type &s,
                                                 const value_type_matrix &ABR, const value_type_matrix &W) const {
    using CholAlgoType = typename CholAlgorithm_Team::type; // Internal (on device), External (on host with CUDA/HIP enabled, TODO: Serial?), Serial (on host without CUDA/HIP)
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using GemmAlgoType = typename GemmAlgorithm_Team::type;

    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;
      const bool conjugate = false;
      const int ndefs = LDL_nopiv<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, conjugate);
      member.team_barrier();
      if (ndefs < 0) {
        // LDL_nopiv (without diag-perturb) encountered zero pivot
        Kokkos::atomic_add(_rval, -1);
        return;
      }

      if (n_m > 0) {
        const value_type one(1), minus_one(-1), zero(0);
        // Apply L^{-1} on off-diagonal
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);
        if (ndefs > 0) {
          // Trsm with zero-diagonals
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                                     ATR);
          // reset zero-diagonal to one
          member.team_barrier();
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
        } else {
          Trsm<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                                ATR);
        }
        member.team_barrier(); // TODO: check when we need barrier

        // Save in workspace
        Copy<Algo::Internal>::invoke(member, W, ATR);
        member.team_barrier();

        // Apply D^{-1} on off-diagonal
        Scale_BlockInverseDiagonals<Side::Left, Algo::Internal> /// row scaling
          ::invoke(member, ATL, ATR);
        member.team_barrier();

        // ABR = -ATR*W
        GemmTriangular<Trans::Transpose, Trans::NoTranspose, Uplo::Upper, GemmAlgoType>::invoke(member, minus_one, ATR,
                                                                                                W, zero, ABR);
      } else if (ndefs > 0) {
        // reset zero-diagonal to one
        Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
      }
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_ldl_var1(MemberType &member, const supernode_type &s, const value_type_matrix &T,
                                                 const value_type_matrix &ABR, const value_type_matrix &W) const {
    using CholAlgoType = typename CholAlgorithm_Team::type;
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using GemmAlgoType = typename GemmAlgorithm_Team::type;

    const value_type one(1), minus_one(-1), zero(0);
    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;

      // Factor diagonal block
      const bool conjugate = false;
      const int ndefs = LDL_nopiv<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, conjugate);
      member.team_barrier();
      if (ndefs < 0) {
        // LDL_nopiv (without diag-perturb) encountered zero pivot
        Kokkos::atomic_add(_rval, -1);
        return;
      }

      if (n_m > 0) {
        // * Update off-diagonal block
        // Apply L^{-T} on off-diagonal (TODO: should we gemm after inversion?)
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);
        if (ndefs > 0) {
          // Trsm with zero-diagonals
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                                     ATR);

          // reset zero diagonal to be one
          member.team_barrier();
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
        } else {
          Trsm<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                                ATR);
        }
        member.team_barrier();

        // compute Inverse of diagobal block (NOTE: T and ABR point to the same address = need to compute inverse before gemm)
        Copy<Algo::Internal>::invoke(member, T, ATL);
        member.team_barrier();
        SetIdentity<Algo::Internal>::invoke(member, ATL, one);
        member.team_barrier();
        Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, T, ATL);
        member.team_barrier();

        // TODO: copy diagonal back
        Kokkos::parallel_for(Kokkos::TeamThreadRange(member, m), [&](const ordinal_type &i) {
          ATL(i,i) = T(i,i);
        });
        member.team_barrier();

        // Save ATR in workspace
        Copy<Algo::Internal>::invoke(member, W, ATR);
        member.team_barrier();

        // Apply D^{-1} on off-diagonal
        Scale_BlockInverseDiagonals<Side::Left, Algo::Internal> /// row scaling
          ::invoke(member, ATL, ATR);
        member.team_barrier();

        // * Update remaining block
        // ABR = -ATR*W
        GemmTriangular<Trans::Transpose, Trans::NoTranspose, Uplo::Upper, GemmAlgoType>::invoke(member, minus_one, ATR,
                                                                                             W, zero, ABR);
      } else {
        if (ndefs > 0) {
          // reset zero diagonals to be one
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
          member.team_barrier();
        }

        // compute Inverse of diagobal block
        Copy<Algo::Internal>::invoke(member, T, ATL);
        member.team_barrier();

        SetIdentity<Algo::Internal>::invoke(member, ATL, one);
        member.team_barrier();

        Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, T, ATL);
        member.team_barrier();
        // TODO: copy diagonal back
        Kokkos::parallel_for(Kokkos::TeamThreadRange(member, m), [&](const ordinal_type &i) {
          ATL(i,i) = T(i,i);
        });
      }
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_ldl_var2(MemberType &member, const supernode_type &s, const value_type_matrix &T,
                                                 const value_type_matrix &ABR, const value_type_matrix &W) const {
    using CholAlgoType = typename CholAlgorithm_Team::type;
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using HerkAlgoType = typename HerkAlgorithm_Team::type;

    const value_type one(1), minus_one(-1), zero(0);
    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;
      // Factor diagonal block
      const bool conjugate = false;
      const int ndefs = LDL_nopiv<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, conjugate);
      member.team_barrier();
      if (ndefs < 0) {
        // LDL_nopiv (without diag-perturb) encountered zero pivot
        Kokkos::atomic_add(_rval, -1);
        return;
      }

      if (n_m > 0) {
        // * Update off-diagonal block
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);
        if (ndefs > 0) {
          // Trsm with zero-diagonals
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                                     ATR);
          // reset zero diagonals to be one
          member.team_barrier();
          Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
        } else {
          Trsm<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::invoke(member, Diag::Unit(), one, ATL,
                                                                           ATR);
        }
        member.team_barrier();

        // Save ATR in workspace
        Copy<Algo::Internal>::invoke(member, W, ATR);
        member.team_barrier();

        // Apply D^{-1} on off-diagonal
        Scale_BlockInverseDiagonals<Side::Left, Algo::Internal> /// row scaling
          ::invoke(member, ATL, ATR);
        member.team_barrier();

        // * Update remaining block
        // ABR = -ATR*W
        GemmTriangular<Trans::Transpose, Trans::NoTranspose, Uplo::Upper, HerkAlgoType>::invoke(member, minus_one, ATR,
                                                                                             W, zero, ABR);
        member.team_barrier();
      } else if (ndefs > 0) {
        // reset zero diagonals to be one
        Trsm_defs<Side::Left, Uplo::Upper, Trans::Transpose, TrsmAlgoType>::reset_zero_diags(member, ATL);
        member.team_barrier();
      }

      // * Invert the whole block row
      Copy<Algo::Internal>::invoke(member, T, ATL);
      member.team_barrier();
      // Set diagonal block to -I
      SetIdentity<Algo::Internal>::invoke(member, ATL, minus_one);
      member.team_barrier();

      // Apply -L^{-1} to the whole block row
      UnmanagedViewType<value_type_matrix> AT(ATL.data(), m, n);
      Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::Unit(), minus_one, T,
                                                                              AT);
      // TODO: copy diagonal back
      //for (int i=0; i<m; i++) ATL(i,i) = T(i,i);
      member.team_barrier();
      Kokkos::parallel_for(Kokkos::TeamThreadRange(member, m), [&](const ordinal_type &i) {
        ATL(i,i) = T(i,i);
      });
    }
  }


  ///
  /// Main Cholesky functions
  ///
  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_chol_var0(MemberType &member, const supernode_type &s,
                                                  const value_type_matrix &ABR) const {
    using CholAlgoType = typename CholAlgorithm_Team::type; // Internal (on device), External (on host with CUDA/HIP enabled, TODO: Serial?), Serial (on host without CUDA/HIP)
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using HerkAlgoType = typename HerkAlgorithm_Team::type;

    int err = 0;
    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;
      if (_tol > 0.0)
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, pivot_backup(member, m * m));
      else
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, ATL);

      member.team_barrier();
      if (err != 0) {
        Kokkos::atomic_add(_rval, 1);
        return;
      }

      if (n_m > 0) {
        const value_type one(1), minus_one(-1), zero(0);
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);
        // chol
        Trsm<Side::Left, Uplo::Upper, Trans::ConjTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), one, ATL,
                                                                                  ATR);
        member.team_barrier();
        Herk<Uplo::Upper, Trans::ConjTranspose, HerkAlgoType>::invoke(member, minus_one, ATR, zero, ABR);
      }
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_chol_var1(MemberType &member, const supernode_type &s, const value_type_matrix &T,
                                                  const value_type_matrix &ABR) const {
    using CholAlgoType = typename CholAlgorithm_Team::type;
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using HerkAlgoType = typename HerkAlgorithm_Team::type;

    int err = 0;
    const value_type one(1), minus_one(-1), zero(0);
    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;

      // Factor diagonal block
      if (_tol > 0.0)
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, pivot_backup(member, m * m));
      else
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, ATL);

      member.team_barrier();
      if (err != 0) {
        Kokkos::atomic_add(_rval, 1);
        return;
      }

      if (n_m > 0) {
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);
        // * Update off-diagonal block
        // Apply L^{-T} on off-diagonal (TODO: should we gemm after inversion?)
        Trsm<Side::Left, Uplo::Upper, Trans::ConjTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), one, ATL,
                                                                                  ATR);

        // compute Inverse of diagobal block (NOTE: T and ABR point to the same address = need to compute inverse before gemm)
        Copy<Algo::Internal>::invoke(member, T, ATL);
        member.team_barrier();
        SetIdentity<Algo::Internal>::invoke(member, ATL, one);
        member.team_barrier();
        Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), one, T, ATL);
        member.team_barrier();

        // * Update remaining block
        // ABR = -ATR'*ATR
        Herk<Uplo::Upper, Trans::ConjTranspose, HerkAlgoType>::invoke(member, minus_one, ATR, zero, ABR);
      } else {
        // compute Inverse of diagobal block
        Copy<Algo::Internal>::invoke(member, T, ATL);
        member.team_barrier();

        SetIdentity<Algo::Internal>::invoke(member, ATL, one);
        member.team_barrier();

        Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), one, T, ATL);
      }
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void factorize_chol_var2(MemberType &member, const supernode_type &s, const value_type_matrix &T,
                                                  const value_type_matrix &ABR) const {
    using CholAlgoType = typename CholAlgorithm_Team::type;
    using TrsmAlgoType = typename TrsmAlgorithm_Team::type;
    using HerkAlgoType = typename HerkAlgorithm_Team::type;

    int err = 0;
    const value_type one(1), minus_one(-1), zero(0);
    const ordinal_type m = s.m, n = s.n, n_m = n - m;
    if (m > 0) {
      value_type *aptr = s.u_buf;
      UnmanagedViewType<value_type_matrix> ATL(aptr, m, m);
      aptr += m * m;
      // Factor diagonal block
      if (_tol > 0.0)
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, _tol, ATL, pivot_backup(member, m * m));
      else
        err = Chol<Uplo::Upper, CholAlgoType>::invoke(member, ATL);
      member.team_barrier();
      if (err != 0) {
        Kokkos::atomic_add(_rval, 1);
        return;
      }

      if (n_m > 0) {
        UnmanagedViewType<value_type_matrix> ATR(aptr, m, n_m);

        // * Update off-diagonal block
        Trsm<Side::Left, Uplo::Upper, Trans::ConjTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), one, ATL,
                                                                                  ATR);
        member.team_barrier();

        // * Update remaining
        Herk<Uplo::Upper, Trans::ConjTranspose, HerkAlgoType>::invoke(member, minus_one, ATR, zero, ABR);
        member.team_barrier();
      }
      // * Invert the whole block row
      Copy<Algo::Internal>::invoke(member, T, ATL);
      member.team_barrier();
      // Set diagonal block to -I
      SetIdentity<Algo::Internal>::invoke(member, ATL, minus_one);
      member.team_barrier();

      // Apply -L^{-1} to the whole block row
      UnmanagedViewType<value_type_matrix> AT(ATL.data(), m, n);
      Trsm<Side::Left, Uplo::Upper, Trans::NoTranspose, TrsmAlgoType>::invoke(member, Diag::NonUnit(), minus_one, T,
                                                                              AT);
    }
  }

  ///
  /// Update functions
  ///
  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void update(MemberType &member, const supernode_type &cur,
                                     const value_type_matrix &ABR) const {

    static constexpr bool runOnHost = run_tacho_on_host_v<typename value_type_matrix::execution_space>;

    const auto info = _info;
    value_type *buf = ABR.data() + ABR.span();
    const ordinal_type sbeg = cur.sid_col_begin + 1, send = cur.sid_col_end - 1;

    const ordinal_type srcbeg = info.sid_block_colidx(sbeg).second, srcend = info.sid_block_colidx(send).second,
                       srcsize = srcend - srcbeg;

    // short cut to direct update
    if ((send - sbeg) == 1) {
      const auto &s = info.supernodes(info.sid_block_colidx(sbeg).first);
      const ordinal_type tgtbeg = info.sid_block_colidx(s.sid_col_begin).second,
                         tgtend = info.sid_block_colidx(s.sid_col_end - 1).second, tgtsize = tgtend - tgtbeg;

      if (srcsize == tgtsize) {
        /* */ value_type *tgt = s.u_buf;
        const value_type *src = (value_type *)ABR.data();

        Kokkos::parallel_for(
            Kokkos::TeamThreadRange(member, srcsize),
            [&, srcsize, src,
             tgt](const ordinal_type &j) { // Value capture is a workaround for cuda + gcc-7.2 compiler bug w/c++14
              const value_type *KOKKOS_RESTRICT ss = src + j * srcsize;
              /* */ value_type *KOKKOS_RESTRICT tt = tgt + j * srcsize;
              Kokkos::parallel_for(Kokkos::ThreadVectorRange(member, j + 1),
                                   [&](const ordinal_type &i) { Kokkos::atomic_add(&tt[i], ss[i]); });
            });
        return;
      }
    }

    const ordinal_type *s_colidx = sbeg < send ? &info.gid_colidx(cur.gid_col_begin + srcbeg) : NULL;

    // loop over target
    // const size_type s2tsize = srcsize*sizeof(ordinal_type)*member.team_size();
    if constexpr(runOnHost) {
      ordinal_type *s2t = (ordinal_type *)buf;
      for (ordinal_type i = sbeg; i < send; ++i) {
        const ordinal_type tgtsid = info.sid_block_colidx(i).first;
        const auto &s = info.supernodes(tgtsid);
        {
          const ordinal_type tgtbeg = info.sid_block_colidx(s.sid_col_begin).second,
                             tgtend = info.sid_block_colidx(s.sid_col_end - 1).second, tgtsize = tgtend - tgtbeg;

          const ordinal_type *t_colidx = &info.gid_colidx(s.gid_col_begin + tgtbeg);
          for (ordinal_type k = 0, l = 0; k < srcsize; ++k) {
            s2t[k] = -1;
            for (; l < tgtsize && t_colidx[l] <= s_colidx[k]; ++l)
              if (s_colidx[k] == t_colidx[l]) {
                s2t[k] = l;
                break;
              }
          }
        }
        {
          UnmanagedViewType<value_type_matrix> A(s.u_buf, s.m, s.n);

          ordinal_type ijbeg = 0;
          for (; s2t[ijbeg] == -1; ++ijbeg)
            ;

          // lock
          while (Kokkos::atomic_compare_exchange(&s.lock, 0, 1))
            TACHO_IMPL_PAUSE;
          Kokkos::store_fence();

          for (ordinal_type jj = ijbeg; jj < srcsize; ++jj) {
            const ordinal_type col = s2t[jj];
            for (ordinal_type ii = ijbeg; ii < srcsize; ++ii) {
              const ordinal_type row = s2t[ii];
              if (row < s.m) {
                A(row, col) += ABR(ii, jj);
              } else
                break;
            }
          }

          // unlock
          s.lock = 0;
          Kokkos::load_fence();
        }
      }
    } else {
      Kokkos::parallel_for(
          Kokkos::TeamThreadRange(member, sbeg, send),
          [&, buf,
           srcsize](const ordinal_type &i) { // Value capture is a workaround for cuda + gcc-7.2 compiler bug w/c++14
            ordinal_type *s2t = ((ordinal_type *)(buf)) + member.team_rank() * srcsize;
            const auto &s = info.supernodes(info.sid_block_colidx(i).first);
            {
              const ordinal_type tgtbeg = info.sid_block_colidx(s.sid_col_begin).second,
                                 tgtend = info.sid_block_colidx(s.sid_col_end - 1).second, tgtsize = tgtend - tgtbeg;

              const ordinal_type *t_colidx = &info.gid_colidx(s.gid_col_begin + tgtbeg);
              Kokkos::parallel_for(
                  Kokkos::ThreadVectorRange(member, srcsize),
                  [&, t_colidx, s_colidx, tgtsize](
                      const ordinal_type &k) { // Value capture is a workaround for cuda + gcc-7.2 compiler bug w/c++14
                    s2t[k] = -1;
                    auto found = lower_bound(&t_colidx[0], &t_colidx[tgtsize - 1], s_colidx[k],
                                             [](ordinal_type left, ordinal_type right) { return left < right; });
                    if (s_colidx[k] == *found) {
                      s2t[k] = found - t_colidx;
                    }
                  });
            }
            {
              UnmanagedViewType<value_type_matrix> A(s.u_buf, s.m, s.n);

              ordinal_type ijbeg = 0;
              for (; s2t[ijbeg] == -1; ++ijbeg)
                ;

              Kokkos::parallel_for(Kokkos::ThreadVectorRange(member, srcsize - ijbeg), [&](const ordinal_type &iii) {
                const ordinal_type ii = ijbeg + iii;
                const ordinal_type row = s2t[ii];
                if (row < s.m) {
                  for (ordinal_type jj = ijbeg; jj < srcsize; ++jj)
                    Kokkos::atomic_add(&A(row, s2t[jj]), ABR(ii, jj));
                }
              });
            }
          });
    }
    return;
  }

  template <int Var> struct FactorizeTag {
    enum { variant = Var };
  };
  struct UpdateTag {};
  struct DummyTag {};

  // ---------------------------------------
  // Functors to factorize
  template <typename MemberType, int Var>
  KOKKOS_INLINE_FUNCTION void operator()(const FactorizeTag<Var> &, const MemberType &member) const {
    const ordinal_type lid = member.league_rank();
    const ordinal_type p = _pbeg + lid;
    const ordinal_type sid = _level_sids(p);
    const ordinal_type mode = _compute_mode(sid);
    if (p < _pend && mode == 1) {
      using factorize_tag_type = FactorizeTag<Var>;

      const auto &s = _info.supernodes(sid);
      const ordinal_type m = s.m, n = s.n, n_m = n - m;
      const auto bufptr = _buf.data() + _buf_ptr(lid);
      if (_ldl) {
        UnmanagedViewType<value_type_matrix> W(bufptr + (n_m*n_m), m, n_m);
        if (factorize_tag_type::variant == 0) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          factorize_ldl_var0(member, s, ABR, W);
        } else if (factorize_tag_type::variant == 1) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          UnmanagedViewType<value_type_matrix> T(bufptr, m, m);
          factorize_ldl_var1(member, s, T, ABR, W);
        } else if (factorize_tag_type::variant == 2 || factorize_tag_type::variant == 3) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          UnmanagedViewType<value_type_matrix> T(bufptr + ABR.span() + W.span(), m, m);
          factorize_ldl_var2(member, s, T, ABR, W);
       }
      } else {
        if (factorize_tag_type::variant == 0) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          factorize_chol_var0(member, s, ABR);
        } else if (factorize_tag_type::variant == 1) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          UnmanagedViewType<value_type_matrix> T(bufptr, m, m);
          factorize_chol_var1(member, s, T, ABR);
        } else if (factorize_tag_type::variant == 2 || factorize_tag_type::variant == 3) {
          UnmanagedViewType<value_type_matrix> ABR(bufptr, n_m, n_m);
          UnmanagedViewType<value_type_matrix> T(bufptr + ABR.span(), m, m);
          factorize_chol_var2(member, s, T, ABR);
       }
      }
    } else if (mode == -1) {
      Kokkos::printf("Error: TeamFunctorFactorizeChol, computing mode is not determined\n");
    } else {
      // skip
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void operator()(const UpdateTag &, const MemberType &member) const {
    const ordinal_type lid = member.league_rank();
    const ordinal_type p = _pbeg + lid;
    if (p < _pend) {
      const ordinal_type sid = _level_sids(p);
      const auto &s = _info.supernodes(sid);
      const ordinal_type n_m = s.n - s.m;
      UnmanagedViewType<value_type_matrix> ABR(_buf.data() + _buf_ptr(lid), n_m, n_m);
      update(member, s, ABR);
    } else {
      // skip
    }
  }

  template <typename MemberType>
  KOKKOS_INLINE_FUNCTION void operator()(const DummyTag &, const MemberType &member) const {
    // do nothing
  }
};
} // namespace Tacho

#endif
