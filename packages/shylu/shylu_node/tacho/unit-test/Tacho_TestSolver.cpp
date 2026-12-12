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
#include <gtest/gtest.h>
#include <Kokkos_Core.hpp>

#include "Tacho_CommandLineParser.hpp"
#include "Tacho_CrsMatrixBase.hpp"
#include "Tacho_Driver.hpp"
#include "Tacho_MatrixMarket.hpp"


/// matrix generator
template <typename CrsMatrixBaseTypeHost>
int generate2dLaplace(const int nx, CrsMatrixBaseTypeHost &A, bool conj) {
  // generate Laplace matrix on 5pt stencil
  int n = nx*nx;
  int nnz = n + 4*nx*(nx-1);

  using value_type = typename CrsMatrixBaseTypeHost::value_type;
  using ATS = Tacho::ArithTraits<value_type>;
  typename CrsMatrixBaseTypeHost::size_type_array    ap("ap", n+1);
  typename CrsMatrixBaseTypeHost::ordinal_type_array aj("aj", nnz);
  typename CrsMatrixBaseTypeHost::value_type_array   ax("ax", nnz);

  value_type FIVE(5.0); 
  value_type mONE; 
  if (std::is_same<value_type, double>::value)
    ATS::set_real(mONE, -1.0);
  if (std::is_same<value_type, Kokkos::complex<double>>::value) {
    ATS::set_real(mONE,  0.0);
    ATS::set_imag(mONE, -1.0);
  }

  nnz = 0;
  ap(0) = 0;
  for (int i=0; i<nx; i++) {
    for (int j=0; j<nx; j++) {
      int k = i*nx + j;
      if (i > 0) {
        aj(nnz) = k-nx;
        ax(nnz) = mONE;
        nnz ++;
      }
      if (j > 0) {
        aj(nnz) = k-1;
        ax(nnz) = mONE;
        nnz ++;
      }
      aj(nnz) = k;
      ax(nnz) = FIVE;
      nnz++;
      if (j < nx-1) {
        aj(nnz) = k+1;
        ax(nnz) = (conj ? ATS::conj(mONE) : mONE);
        nnz ++;
      }
      if (i < nx-1) {
        aj(nnz) = k+nx;
        ax(nnz) = (conj ? ATS::conj(mONE) : mONE);
        nnz ++;
      }
      ap(k+1) = nnz;
    }
  }
  A.clear();
  A.setExternalMatrix(n, n, nnz, ap, aj, ax);
  return nnz;
}


// main test driver
template <typename value_type>
int driver(const std::string file, const std::string rhs, const int nx,
           const std::string method_name, const int variant, const int nrhs, const bool conj = true,
           const bool store_transpose = false, const bool single_solve = true, const bool single_setup = true,
           const bool team_on_user_stream = false, const bool perturb = false) {
  int method = 1; // 1 - Chol, 2 - LDL, 3 - SymLU
  if (method_name == "ldl-nopiv")
    method = 0;
  else if (method_name == "chol")
    method = 1;
  else if (method_name == "ldl")
    method = 2;
  else if (method_name == "lu")
    method = 3;
  else {
    std::cout << "Error: not supported solution method\n";
    return -1;
  }

  using device_type = typename Tacho::UseThisDevice<Kokkos::DefaultExecutionSpace>::type;
  using host_device_type = typename Tacho::UseThisDevice<Kokkos::DefaultHostExecutionSpace>::type;

  const bool detail = false;
  const bool verbose = true;
#if !defined(KOKKOS_ENABLE_SYCL)
  Tacho::printExecSpaceConfiguration<typename device_type::execution_space>("DeviceSpace", detail);
#endif
  Tacho::printExecSpaceConfiguration<typename host_device_type::execution_space>("HostSpace", detail);
  std::cout << std::endl << "    --------------------- " << std::endl;
  if (std::is_same<value_type, double>::value)
    std::cout << "     Scalar Type:: double " << std::endl;
  if (std::is_same<value_type, Kokkos::complex<double>>::value)
    std::cout << "     Scalar Type:: complex<double> " << std::endl;
  std::cout << "     Method Name:: " << method_name << std::endl;
  std::cout << "     Solver Type:: " << variant << std::endl;
  std::cout << "          # RHSs:: " << nrhs << std::endl;
  std::cout << "     Matrix File:: " << file << std::endl;
  std::cout << "        RHS File:: " << rhs << std::endl;
  if (!single_setup) std::cout << "     Multiple Init calls" << std::endl;
  if (!single_solve) std::cout << "     Mixed LU/Chol solve" << std::endl;
  std::cout << "    --------------------- " << std::endl << std::endl;

  int r_val = -1;
  try {
    /// crs matrix format and dense multi vector
    using CrsMatrixBaseTypeHost = Tacho::CrsMatrixBase<value_type, host_device_type>;
    using DenseMultiVectorType = Kokkos::View<value_type **, Kokkos::LayoutLeft, device_type>;

    /// read a spd matrix of matrix market format
    CrsMatrixBaseTypeHost A;
    if (file != "") {
      int mm_base = 1;
      bool sanitize = false;
      if (Tacho::MatrixMarket<value_type>::read(file, A, mm_base, sanitize, verbose) != 0) {
        std::cout << "Failed in open the file: " << file << std::endl;
        return -1;
      }
    } else {
      std::cout << " Generate 2D Laplace matrix(nx = " << nx << ")" << std::endl;
      generate2dLaplace(nx, A, conj);
    }

    /// create tacho solver
    Tacho::Driver<value_type, device_type> solver;

    /// set common options
    solver.setVerbose(verbose);
    if (store_transpose) {
      std::cout << "  > Using explicit transpose " << std::endl;
      solver.storeExplicitTranspose(true);
    }
    if (team_on_user_stream) {
      /// one-stream
      std::cout << " Using user stream-0 for team/batched kernels" << std::endl;
      solver.setLevelSetOptionNumStreams(1, team_on_user_stream);
    }
    std::cout << std::endl;

    /// levelset options
    ///  forcing to have a few device factor/solve tasks
    int device_factor_thres = 10;
    int device_solve_thres = 10;
    solver.setLevelSetOptionDeviceFunctionThreshold(device_factor_thres, device_solve_thres);
    if (perturb) {
      // Special case: to test non-pivot LDL with singular matrix
      //  with 10-by-10 and 80-by-80 block with zero row/col
      if (nx == 0) {
        // forcing to run sparse-code (not small matrix)
        solver.setSmallProblemThresholdsize(0);
        solver.setLevelSetOptionDeviceFunctionThreshold(20, device_solve_thres);
      }
      std::cout << " Testing non-pivot LDL with singular matrix\n" << std::endl;
    }
    auto values_on_device = Kokkos::create_mirror_view(typename device_type::memory_space(), A.Values());

    int num_setups = (single_setup ? 1 : 2); // number of symbolic calls
    DenseMultiVectorType
      b("b", A.NumRows(), 1), // rhs multivector
      x("x", A.NumRows(), 1), // solution multivector
      t("t", A.NumRows(), 1); // temp workspace (store permuted rhs)

    for (int s = 0; s < num_setups; s++) {
      // set initial method/variant to test
      solver.setSolutionMethod(method);
      solver.setLevelSetOptionAlgorithmVariant(variant);

      /// initialize
      r_val = solver.analyze(A.NumRows(), A.RowPtr(), A.Cols());
      if(r_val == 0) {
        r_val = solver.initialize();
      }
      int start_step = (perturb ? 2 : 0);
      int num_solves = 3; // number of numeric + solve calls
      for (int step = start_step; step < num_solves && r_val == 0; step++) {
        std::cout << "\n == step = " << step << " ==\n\n";
        if (step > 0) {
          // perturb the first element (diagonal if Laplace), on host
          A.Values()[0]+=value_type(step);
        }
        // copy A to device
        Kokkos::deep_copy(values_on_device, A.Values());
        if (step%3 == 0) {
          /// > default
          solver.shiftDiagonal(0);
          solver.useDefaultPivotTolerance(-1);
        } else if (step%3 == 1) {
          /// > test "shift diag" code path
          solver.shiftDiagonal(1);
          solver.useDefaultPivotTolerance(-1);
        } else {
          /// > test "replace tiny pivot" code path
          solver.shiftDiagonal(0);
          if (method == 0) {
            // with tol = eps for non-pivot LDL
            solver.useDefaultPivotTolerance(1);
          } else {
            // with tol = sqrt(eps)||A||
            solver.useDefaultPivotTolerance(3);
          }
        }
        /// do numerical factorization
        if (single_solve) {
          r_val = solver.factorize(values_on_device);
        } else {
          if (single_solve || step%2 == 1) {
            // User-specified method
            r_val = solver.factorize(values_on_device);
          } else {
            // Chol
            r_val = solver.factorize(values_on_device, 1);
          }
        }
        typename Tacho::ArithTraits<value_type>::mag_type shift = solver.currentShift();
        std::cout << "  > Diagonal entries shifted by " << shift << std::endl << std::endl;

        /// solve
        // first solve with one RHS, and then with "nrhs" for the rest
        if (step == 0) {
          Kokkos::resize(b, A.NumRows(), 1); // rhs multivector
          Kokkos::resize(x, A.NumRows(), 1); // solution multivector
          Kokkos::resize(t, A.NumRows(), 1); // temp workspace (store permuted rhs)
        } else if (step == 1) {
          Kokkos::resize(b, A.NumRows(), nrhs); // rhs multivector
          Kokkos::resize(x, A.NumRows(), nrhs); // solution multivector
          Kokkos::resize(t, A.NumRows(), nrhs); // temp workspace (store permuted rhs)
        }
        if(r_val == 0) {
          const value_type zero(0.0);
          const value_type one (1.0);
          if (rhs != "") {
            if(Tacho::MatrixMarket<value_type>::readDenseVectors(rhs, b, verbose) != 0) {
              std::cout << "Failed in open the rhs file: " << rhs << std::endl;
              return -1;
            }
          } else {
            if (true) {
              Kokkos::deep_copy (b, one);
            } else {
              Kokkos::deep_copy (x, one);
              solver.computeSpMV(values_on_device, x, b);
            }
          }
          Kokkos::deep_copy (x, zero);
          Kokkos::deep_copy (t, zero);
          r_val = solver.solve(x, b, t);
        }
        if(r_val == 0) {
          const double tol = 0.0000000001;
          const double res = solver.computeRelativeResidual(values_on_device, x, b, shift);
          r_val = (res <= tol ? 0 : -1);
          std::cout << " res = " << res << " tol = " << tol << " (rval = " << r_val << ")"
                    << std::endl << std::endl;
        }
      } // end of for steps

      // release before next initialize
      solver.release();
    }
    A.clear();
  } catch (const std::exception &e) {
    r_val = -1;
    std::cerr << "Error: exception is caught: \n" << e.what() << "\n";
  } catch (...) {
    r_val = -1;
    std::cerr << "Error: unknown exception is caught\n";
  }
  return r_val;
}

// tests
//  Cholesky
#define TACHO_CHOL_TEST( SCALAR ) \
  /* Chol */                                                              \
  /* > single RHS */                                                      \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 0, 1, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 1, 1, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 2, 1, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 3, 1, conj), 0);        \
  /* > explicit transpose */                                              \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 3, 1, conj, true), 0);  \
  /* > multiple RHSs */                                                   \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 0, 5, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 1, 5, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 2, 5, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 3, 5, conj), 0);        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 3, 5, conj, true), 0);  \
  /* > one-stream */                                                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 0, 1, conj, false, true, true, true), 0); \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 1, 1, conj, false, true, true, true), 0); \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", 2, 1, conj, false, true, true, true), 0);

#define TACHO_CHOL_SEQ_TEST( SCALAR ) \
  /* > sequential path */                                        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", -1, 1, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "chol", -1, 5, conj), 0);

TEST( Solver, Chol ) {
  std::string file = ""; 
  std::string  rhs = ""; 
  const int nx = 100;
  // complex-Hermitian
  const bool conj = true;
  TACHO_CHOL_TEST( double )
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_CHOL_SEQ_TEST( double )
#endif
  EXPECT_EQ(driver<double>(file, rhs, 5, "chol", 0, 1, conj), 0);

#ifdef TACHO_INST_COMPLEX_DOUBLE
  //// > complex Hermitian
  TACHO_CHOL_TEST( Kokkos::complex<double> )
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_CHOL_SEQ_TEST( Kokkos::complex<double> )
#endif
#endif
}

//  LU
#define TACHO_LU_TEST( SCALAR ) \
  /* > single RHS */                                                              \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 0, 1, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 1, 1, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 2, 1, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 3, 1, conj), 0);                  \
  /* > multiple RHSs */                                                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 0, 5, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 1, 5, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 2, 5, conj), 0);                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 3, 5, conj), 0);                  \
  /* > one-stream */                                                              \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 0, 1, conj, false, true, true, true), 0); \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 1, 1, conj, false, true, true, true), 0); \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 2, 1, conj, false, true, true, true), 0);

#define TACHO_LU_CHOL_TEST( SCALAR ) \
  /* multiple symbolic calls */                                                   \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 3, 5, conj, false, false, false), 0); \
  /* with mixed LU or Chol */                                                     \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 0, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 1, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 2, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 3, 1, conj, false, false), 0);    \
  /* multiple RHSs */                                                             \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 0, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 1, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 2, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", 3, 5, conj, false, false), 0);

#define TACHO_LU_SEQ_TEST( SCALAR ) \
  /* > sequential path */                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", -1, 1, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "lu", -1, 5, conj), 0);  \

TEST( Solver, LU ) {
  // LU
  std::string file = "";
  std::string  rhs = "";
  const int nx = 100;
  // > conjugate
  bool conj = true;
  TACHO_LU_TEST( double )
  TACHO_LU_CHOL_TEST( double )
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_LU_SEQ_TEST( double )
#endif

#ifdef TACHO_INST_COMPLEX_DOUBLE
  //// > complex Hermitian
  TACHO_LU_TEST( Kokkos::complex<double> )
  TACHO_LU_CHOL_TEST( Kokkos::complex<double> )
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_LU_SEQ_TEST( Kokkos::complex<double> )
#endif
  //// > complex symmetric
  conj = false;
  TACHO_LU_TEST( Kokkos::complex<double> )
  //// no LU_CHOL for complex symmetric (chol is only for Hermitian)
  /* TACHO_LU_CHOL_TEST( Kokkos::complex<double> ) */
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_LU_SEQ_TEST( Kokkos::complex<double> )
#endif
#endif
}

#if !defined(KOKKOS_ENABLE_SYCL)
//  LDL
#define TACHO_LDL_TEST( SCALAR ) \
  /* > single RHS */                                                                        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 0, 1, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 1, 1, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 2, 1, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 3, 1, conj), 0);                           \
  /* > explicit transpose */                                                                \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 3, 1, conj, true), 0);                     \
  /* > multiple RHSs */                                                                     \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 0, 5, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 1, 5, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 2, 5, conj), 0);                           \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 3, 5, conj), 0);                           \
  /* > one-stream */                                                                        \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 0, 1, conj, false, true, true, true), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 1, 1, conj, false, true, true, true), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 2, 1, conj, false, true, true, true), 0); 

#define TACHO_LDL_CHOL_TEST( SCALAR ) \
  /* with mixed LDL or Chol, only for double or float */                           \
  /* Chol is for Hermitian, LDL for Symmetrix */                                   \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 0, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 1, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 2, 1, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 3, 1, conj, false, false), 0);    \
  /* with multiple RHSs */                                                         \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 0, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 1, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 2, 5, conj, false, false), 0);    \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", 3, 5, conj, false, false), 0);    \

#define TACHO_LDL_SEQ_TEST( SCALAR ) \
  /* > sequential path */                                          \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", -1, 1, conj), 0); \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl", -1, 5, conj), 0); \

TEST( Solver, LDL ) {
  // LDL
  std::string file = "";
  std::string  rhs = "";
  const int nx = 100;
  // complex-symmetric
  const bool conj = false;
  TACHO_LDL_TEST( double )
  TACHO_LDL_CHOL_TEST( double )
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_LDL_SEQ_TEST( double )
#endif

#ifdef TACHO_INST_COMPLEX_DOUBLE
  //// > complex
  TACHO_LDL_TEST( Kokkos::complex<double> )
  //// > LDL + Chol (not for complex because Chol is for Hermitian, LDL is for complex symmetric)
  /* TACHO_LDL_CHOL_TEST( Kokkos::complex<double> ) */
#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  TACHO_LDL_SEQ_TEST( Kokkos::complex<double> )
#endif
#endif
}
#endif

// Non-piv LDL
#define TACHO_NOPIV_TEST( SCALAR ) \
  /* > single RHS */                                                     \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 0, 1, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 1, 1, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 2, 1, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 3, 1, conj), 0);  \
  /* > multiple RHSs */                                                  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 0, 5, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 1, 5, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 2, 5, conj), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 3, 5, conj), 0);  \
// Mix Non-piv LDL & Chol (cannot do for complex)
#define TACHO_NOPIV_CHOL_TEST( SCALAR ) \
  /* with mixed nopiv-LDL or Chol, only for double or float */                         \
  /* Chol for Hermitian and LDL for symmetrix */                                       \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 0, 1, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 1, 1, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 2, 1, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 3, 1, conj, false, false), 0);  \
  /*EXPECT_EQ(driver<double>(file, rhs, nx, "ldl-nopiv", 3, 1, conj, true), 0);*/      \
  /* with mixed nopiv-LDL or Chol */                                                   \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 0, 5, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 1, 5, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 2, 5, conj, false, false), 0);  \
  EXPECT_EQ(driver<SCALAR>(file, rhs, nx, "ldl-nopiv", 3, 5, conj, false, false), 0);  \
  /*EXPECT_EQ(driver<double>(file, rhs, nx, "ldl-nopiv", 3, 5, conj, true), 0);*/ 

TEST( Solver, NonPivLDL ) {
  // Non-piv LDL
  std::string file = "";
  std::string  rhs = "";
  const int nx = 100;
  // complex-symmetric
  const bool conj = false;
  TACHO_NOPIV_TEST( double )
  TACHO_NOPIV_CHOL_TEST( double )
  // testing with singular matrix (sparse or dense moode with small-matrix)
  // > testing small-matrix path with singular matrix
  EXPECT_EQ(driver<double>("small_singular.mtx", "small_singular_b.mtx", nx, "ldl-nopiv", 0, 1, conj, false, true, true, false, true), 0);
  // > testing regular sparse-matrix path with singular matrix
  EXPECT_EQ(driver<double>("small_singular.mtx", "small_singular_b.mtx",  0, "ldl-nopiv", 0, 1, conj, false, true, true, false, true), 0);
  /// > testing small-matrix path
  EXPECT_EQ(driver<double>(file, rhs, 5, "ldl-nopiv", 0, 1, conj, false, false), 0);
  //#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP) && !defined(KOKKOS_ENABLE_SYCL)
  //// > sequential path
  //EXPECT_EQ(driver<double>(file, "ldl-nopiv", -1, 1), 0);
  //EXPECT_EQ(driver<double>(file, "ldl-nopiv", -1, 5), 0);
  //#endif

#ifdef TACHO_INST_COMPLEX_DOUBLE
  //// > complex
  TACHO_NOPIV_TEST( Kokkos::complex<double> )
  /// > testing small-matrix path (just LDL (symmetric), without chol (hermitian))
  EXPECT_EQ(driver<Kokkos::complex<double>>(file, rhs, 5, "ldl-nopiv", 0, 1, conj, false), 0);
  //// > Non-piv LDL + Chol (not for complex because Chol is for Hermitian, LDL is for complex symmetric)
  /* TACHO_NOPIV_CHOL_TEST( Kokkos::complex<double> ) */
#endif
}

int main(int argc, char *argv[]) {
  int info = 0;
  Kokkos::initialize(argc, argv);
  {
     ::testing::InitGoogleTest(&argc, argv);
     info = RUN_ALL_TESTS();
  }
  Kokkos::finalize();
  return info;
}

