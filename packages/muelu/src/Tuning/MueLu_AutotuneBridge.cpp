// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "MueLu_AutotuneBridge.hpp"

namespace MueLu {
namespace Autotune {

#define MUELU_ETI_GROUP(Scalar, LocalOrdinal, GlobalOrdinal, Node)                                            \
  template StartupTuningResult<Scalar, LocalOrdinal, GlobalOrdinal, Node>                                    \
  RunStartupTuning<Scalar, LocalOrdinal, GlobalOrdinal, Node>(                                               \
      const Teuchos::RCP<Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>>& op,                    \
      const Teuchos::ParameterList& baseParams,                                                              \
      const Teuchos::ParameterList& fullParams,                                                              \
      const ParsedSpec& spec);

#include <MueLu_ETI_4arg.hpp>

}  // namespace Autotune
}  // namespace MueLu
