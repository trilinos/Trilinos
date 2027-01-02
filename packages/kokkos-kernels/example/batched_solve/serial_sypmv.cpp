// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#include <Kokkos_Core.hpp>
#include <Kokkos_Random.hpp>
#include <KokkosBatched_Sypmv.hpp>

using ExecutionSpace = Kokkos::DefaultExecutionSpace;

/// \brief Example of batched sypmv
/// Perform a symmetric matrix-vector multiplication with packed storage, where
///   A: [[ 1, 0,  0,  0],
///       [ 3, 3,  0,  0],
///       [ 2, 1,  9,  0],
///       [ 0, 2, -5, 27]]
///   x: [1, 2, 3, 4], y: [5, 6, 7, 8]
///   alpha: 1.5, beta: 1.2
///
/// After, y = alpha * A * x + beta * y, it will give
///   y: [-10.5, -4.8, 72.9, 188.1]
///
/// \note
/// Only the upper or lower triangular part of A is referenced
/// Then, we compute y := alpha * A * x + beta * y as if A were symmetric.
int main(int /*argc*/, char** /*argv*/) {
  Kokkos::initialize();
  {
    using View2DType = Kokkos::View<double**, ExecutionSpace>;
    const int Nb = 10, n = 4;
    const int packed_size = n * (n + 1) / 2;

    // Matrix A in packed storage
    View2DType ap("ap", Nb, packed_size);

    // Vector x and y
    View2DType x("x", Nb, n), y("y", Nb, n), Ref("Ref", Nb, n);

    // Initialize A, x and y
    auto h_ap  = Kokkos::create_mirror_view(ap);
    auto h_x   = Kokkos::create_mirror_view(x);
    auto h_y   = Kokkos::create_mirror_view(y);
    auto h_Ref = Kokkos::create_mirror_view(Ref);

    // Upper triangular matrix
    for (int ib = 0; ib < Nb; ib++) {
      // Fill vector x
      for (int i = 0; i < n; i++) {
        h_x(ib, i) = i + 1;
      }

      // Fill vector y
      for (int i = 0; i < n; i++) {
        h_y(ib, i) = 5 + i;
      }

      // Fill the matrix ap
      h_ap(ib, 0) = 1;
      h_ap(ib, 1) = 3;
      h_ap(ib, 2) = 2;
      h_ap(ib, 3) = 0;
      h_ap(ib, 4) = 3;
      h_ap(ib, 5) = 1;
      h_ap(ib, 6) = 2;
      h_ap(ib, 7) = 9;
      h_ap(ib, 8) = -5;
      h_ap(ib, 9) = 27;

      h_Ref(ib, 0) = 25.5;
      h_Ref(ib, 1) = 37.2;
      h_Ref(ib, 2) = 24.9;
      h_Ref(ib, 3) = 155.1;
    }
    Kokkos::deep_copy(ap, h_ap);
    Kokkos::deep_copy(x, h_x);
    Kokkos::deep_copy(y, h_y);

    // Compute y = alpha * A * x + beta * y
    const double alpha = 1.5, beta = 1.2;
    ExecutionSpace exec;
    using policy_type = Kokkos::RangePolicy<ExecutionSpace, Kokkos::IndexType<int>>;
    policy_type policy{exec, 0, Nb};
    Kokkos::parallel_for(
        "sypmv", policy, KOKKOS_LAMBDA(int ib) {
          auto sub_ap = Kokkos::subview(ap, ib, Kokkos::ALL);
          auto sub_x  = Kokkos::subview(x, ib, Kokkos::ALL);
          auto sub_y  = Kokkos::subview(y, ib, Kokkos::ALL);

          // y = alpha * A * x + beta * y
          KokkosBatched::SerialSypmv<KokkosBatched::Uplo::Lower, false>::invoke(alpha, sub_ap, sub_x, beta, sub_y);
        });

    // Confirm that the results are correct
    Kokkos::deep_copy(h_y, y);
    bool correct = true;
    double eps   = 1.0e-12;
    for (int ib = 0; ib < Nb; ib++) {
      for (int i = 0; i < n; i++) {
        if (Kokkos::abs(h_y(ib, i) - h_Ref(ib, i)) > eps) correct = false;
      }
    }

    if (correct) {
      std::cout << "sypmv works correctly!" << std::endl;
    }
  }
  Kokkos::finalize();
}
