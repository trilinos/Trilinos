// @HEADER
// *****************************************************************************
//           Amesos2: Templated Direct Sparse Solver Package
//
// Copyright 2011 NTESS and the Amesos2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <string>

#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_VerboseObject.hpp>
#include <Teuchos_FancyOStream.hpp>
#include <Teuchos_Array.hpp>
#include <Teuchos_Tuple.hpp>
#include <Teuchos_as.hpp>
#include <Teuchos_RCP.hpp>
#include <Teuchos_OrdinalTraits.hpp>
#include <Teuchos_ScalarTraits.hpp>

#include <Tpetra_Core.hpp>
#include <Tpetra_CrsMatrix.hpp>
#include <Tpetra_Map.hpp>
#include <Tpetra_MultiVector.hpp>
#include <MatrixMarket_Tpetra.hpp> // for loading matrices from file

#include "Amesos2.hpp"
#include "Amesos2_Meta.hpp"

namespace {

  using std::cout;
  using std::endl;
  using std::string;

  using Teuchos::as;
  using Teuchos::RCP;
  using Teuchos::ArrayRCP;
  using Teuchos::rcp;
  using Teuchos::rcpFromRef;
  using Teuchos::Comm;
  using Teuchos::Array;
  using Teuchos::ArrayView;
  using Teuchos::tuple;
  using Teuchos::ScalarTraits;
  using Teuchos::OrdinalTraits;
  using Teuchos::FancyOStream;
  using Teuchos::VerboseObjectBase;

  using Tpetra::global_size_t;
  using Tpetra::CrsMatrix;
  using Tpetra::MultiVector;
  using Tpetra::Map;
  using Tpetra::createContigMap;
  using Tpetra::createUniformContigMap;

  using Amesos2::Superludist;

  typedef Tpetra::Map<>::node_type Node;

  bool testMpi = true;

  // Where to look for input files
  string filedir;

  TEUCHOS_STATIC_SETUP()
  {
    Teuchos::CommandLineProcessor &clp = Teuchos::UnitTestRepository::getCLP();
    clp.setOption("filedir",&filedir,"Directory of matrix files.");
    clp.addOutputSetupOptions(true);
    clp.setOption("test-mpi", "test-serial", &testMpi,
                  "Test MPI by default or force serial test.  In a serial build,"
                  " this option is ignored and a serial comm is always used." );
  }

  RCP<const Comm<int> > getDefaultComm()
  {
    RCP<const Comm<int> > ret;
    if( testMpi ){
      ret = Tpetra::getDefaultComm();
    } else {
      ret = rcp(new Teuchos::SerialComm<int>());
    }
    return ret;
  }


  /*
   * UNIT TESTS
   */

  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, Initialization, SCALAR, LO, GO )
  {
    /* Test correct initialization of the Solver instance
     *
     * - All Constructors
     * - Correct initialization of class members
     * - Correct typedefs
     */
    typedef ScalarTraits<SCALAR> ST;
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;
    typedef Superludist<MAT,MV> SOLVER;

    const GO INVALID = OrdinalTraits<GO>::invalid();
    RCP<const Comm<int> > comm = getDefaultComm();
    const size_t numprocs = comm->getSize();
    const size_t rank     = comm->getRank();
    // create a Map
    const size_t numLocal = 10;
    RCP<Map<LO,GO,Node> > map = rcp( new Map<LO,GO,Node>(INVALID,numLocal,0,comm) );
    // create a Matrix
    // (adding offdiagonals because calling parmetis with diagonal matrix may cause an error
    //  "PARMETIS ERROR adjncy is NULL")
    RCP<MAT> eye = rcp( new MAT(map,2) );
    GO base = numLocal*rank;
    for( size_t i = 0; i < numLocal; ++i ){
      eye->insertGlobalValues(base+i,tuple<GO>(base+i),tuple<SCALAR>(ST::one()));
      if (1+base+i <= numLocal*numprocs-1 ) {
        eye->insertGlobalValues(base+i,tuple<GO>(1+base+i),tuple<SCALAR>(-ST::one()));
      }
    }
    eye->fillComplete();

    // Create X
    RCP<MV> X = rcp(new MV(map,11));
    X->randomize();

    // Create B
    RCP<MV> B = rcp(new MV(map,11));
    B->randomize();

    // Constructor from Factory.  Every overloaded Factory method
    // eventually calls the same/only Solver constructor
    RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST",eye,X,B);

    TEST_ASSERT( solver->getStatus().getNumSymbolicFact() == 0 );
    TEST_ASSERT( solver->getStatus().getNumNumericFact() == 0 );
    TEST_ASSERT( solver->getStatus().getNumSolve() == 0 );

    // The following should all pass at compile time
    TEST_ASSERT( (std::is_same_v<MAT,typename SOLVER::matrix_type>) );
    TEST_ASSERT( (std::is_same_v<MV,typename SOLVER::vector_type>) );
    TEST_ASSERT( (std::is_same_v<SCALAR,typename SOLVER::scalar_type>) );
    TEST_ASSERT( (std::is_same_v<LO,typename SOLVER::local_ordinal_type>) );
    TEST_ASSERT( (std::is_same_v<GO,typename SOLVER::global_ordinal_type>) );
    TEST_ASSERT( (std::is_same_v<global_size_t,typename SOLVER::global_size_type>) );
    // TEST_ASSERT( (std::is_same_v<Node,typename SOLVER::node_type>) );
  }


  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, SymbolicFactorization, SCALAR, LO, GO )
  {
    typedef ScalarTraits<SCALAR> ST;
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;

    const GO INVALID = OrdinalTraits<GO>::invalid();
    RCP<const Comm<int> > comm = getDefaultComm();
    const size_t numprocs = comm->getSize();
    const size_t rank     = comm->getRank();
    // create a Map
    const size_t numLocal = 10;
    RCP<Map<LO,GO,Node> > map = rcp( new Map<LO,GO,Node>(INVALID,numLocal,0,comm) );
    // create a Matrix
    // (adding offdiagonals because calling parmetis with diagonal matrix may cause an error
    //  "PARMETIS ERROR adjncy is NULL")
    RCP<MAT> eye = rcp( new MAT(map,2) );
    GO base = numLocal*rank;
    for( size_t i = 0; i < numLocal; ++i ){
      eye->insertGlobalValues(base+i,tuple<GO>(base+i),tuple<SCALAR>(ST::one()));
      if (1+base+i <= numLocal*numprocs-1 ) {
        eye->insertGlobalValues(base+i,tuple<GO>(1+base+i),tuple<SCALAR>(-ST::one()));
      }
    }
    eye->fillComplete();

    // Create X
    RCP<MV> X = rcp(new MV(map,11));
    X->randomize();

    // Create B
    RCP<MV> B = rcp(new MV(map,11));
    B->randomize();

    // Constructor from Factory
    RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST",eye,X,B);

    solver->symbolicFactorization();
  }

  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, NumericFactorization, SCALAR, LO, GO )
  {
    typedef ScalarTraits<SCALAR> ST;
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;

    const GO INVALID = OrdinalTraits<GO>::invalid();
    RCP<const Comm<int> > comm = getDefaultComm();
    const size_t numprocs = comm->getSize();
    const size_t rank     = comm->getRank();
    // create a Map
    const size_t numLocal = 10;
    RCP<Map<LO,GO,Node> > map = rcp( new Map<LO,GO,Node>(INVALID,numLocal,0,comm) );
    // create a Matrix
    // (adding offdiagonals because calling parmetis with diagonal matrix may cause an error
    //  "PARMETIS ERROR adjncy is NULL")
    RCP<MAT> eye = rcp( new MAT(map,2) );
    GO base = numLocal*rank;
    for( size_t i = 0; i < numLocal; ++i ){
      eye->insertGlobalValues(base+i,tuple<GO>(base+i),tuple<SCALAR>(ST::one()));
      if (1+base+i <= numLocal*numprocs-1 ) {
        eye->insertGlobalValues(base+i,tuple<GO>(1+base+i),tuple<SCALAR>(-ST::one()));
      }
    }
    eye->fillComplete();

    // Create X
    RCP<MV> X = rcp(new MV(map,11));
    X->randomize();

    // Create B
    RCP<MV> B = rcp(new MV(map,11));
    B->randomize();

    // Constructor from Factory
    RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST",eye,X,B);

    solver->symbolicFactorization().numericFactorization();

    // Good way to check the factors L and U?  Probs not, since they are private members
  }

  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, NonContgGID, SCALAR, LO, GO )
  {
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef ScalarTraits<SCALAR> ST;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;
    typedef typename ST::magnitudeType Mag;

    using Tpetra::global_size_t;
    using Teuchos::tuple;
    using Teuchos::RCP;
    using Teuchos::rcp;
    using Scalar = SCALAR;

    RCP<const Comm<int> > comm = Tpetra::getDefaultComm();

    const size_t myRank = comm->getRank();
    const global_size_t numProcs = comm->getSize();

    // Unit test created for 2 processes
    if ( numProcs == 2 ) {

      const GO numVectors = 1;
      const GO nrows = 6;

      const GO numGlobalEntries = nrows;
      const LO numLocalEntries = nrows / numProcs;

      // Create non-contiguous Map
      // This example: np 2 leads to GIDS: proc0 - 0,2,4  proc 1 - 1,3,5
      Teuchos::Array<GO> elementList(numLocalEntries);
      for ( LO k = 0; k < numLocalEntries; ++k ) {
        elementList[k] = myRank + k*numProcs + 4*myRank;
      }

      typedef Tpetra::Map<LO,GO>  map_type;
      RCP< const map_type > map = rcp( new map_type(numGlobalEntries, elementList, 0, comm) );
      TEUCHOS_TEST_FOR_EXCEPTION(
          comm->getSize () > 1 && map->isContiguous (),
          std::logic_error,
          "SuperLU_DIST NonContigGID Test: The non-contiguous map claims to be contiguous.");

      RCP<MAT> A = rcp( new MAT(map,3) ); // max of three entries in a row
      A->setObjectLabel("A");

      /*
       * We will solve a system with a known solution, for which we will be using
       * the following matrix:
       *
       *  GID  0   2   4   5   7   9
       * [ 0 [ 7,  0, -3,  0, -1,  0 ]
       *   2 [ 2,  8,  0,  0,  0,  0 ]
       *   4 [ 0,  0,  1,  0,  0,  0 ]
       *   5 [-3,  0,  0,  5,  0,  0 ]
       *   7 [ 0, -1,  0,  0,  4,  0 ]
       *   9 [ 0,  0,  0, -2,  0,  6 ] ]
       *
       */

      // Construct matrix
      if( myRank == 0 ){
        A->insertGlobalValues(0,tuple<GO>(0,4,7),tuple<Scalar>(7,-3,-1));
        A->insertGlobalValues(2,tuple<GO>(0,2),tuple<Scalar>(2,8));
        A->insertGlobalValues(4,tuple<GO>(4),tuple<Scalar>(1));
        A->insertGlobalValues(5,tuple<GO>(0,5),tuple<Scalar>(-3,5));
        A->insertGlobalValues(7,tuple<GO>(2,7),tuple<Scalar>(-1,4));
        A->insertGlobalValues(9,tuple<GO>(5,9),tuple<Scalar>(-2,6));
      }

      A->fillComplete();

      TEUCHOS_TEST_FOR_EXCEPTION(
          comm->getSize () > 1 && A->getMap()->isContiguous (),
          std::logic_error,
          "SuperLU_DIST NonContigGID Test: The non-contiguous map of A claims to be contiguous.");


      // Create X with random values
      RCP<MV> X = rcp(new MV(map,numVectors));
      X->setObjectLabel("X");
      X->randomize();

      /* Create B, use same GIDs
       *
       * Use RHS:
       *
       *  [[-7]
       *   [18]
       *   [ 3]
       *   [17]
       *   [18]
       *   [28]]
       */
      RCP<MV> B = rcp(new MV(map,numVectors));
      B->setObjectLabel("B");
      GO rowids[nrows] = {0,2,4,5,7,9};
      Scalar data[nrows] = {-7,18,3,17,18,28};
      for( GO i = 0; i < nrows; ++i ){
        if( B->getMap()->isNodeGlobalElement(rowids[i]) ){
          B->replaceGlobalValue(rowids[i],0,data[i]);
        }
      }

      TEUCHOS_TEST_FOR_EXCEPTION(
          comm->getSize () > 1 && X->getMap()->isContiguous () && B->getMap()->isContiguous (),
          std::logic_error,
          "SuperLU_DIST NonContigGID Test: The non-contiguous maps of X or B claims to be contiguous.");


      // Create solver interface with Amesos2 factory method
      RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST", A, X, B);

      // Create a Teuchos::ParameterList to hold solver parameters
      Teuchos::ParameterList amesos2_params("Amesos2");
      amesos2_params.sublist("SuperLU_DIST").set("IsContiguous", false, "Are GIDs Contiguous");

      solver->setParameters( Teuchos::rcpFromRef(amesos2_params) );

      solver->symbolicFactorization().numericFactorization().solve();


      /* Check the solution
       *
       * Should be:
       *
       *  [[1]
       *   [2]
       *   [3]
       *   [4]
       *   [5]
       *   [6]]
       */
      // Solution Vector for later comparison
      RCP<MV> Xhat = rcp(new MV(map,numVectors));
      Xhat->setObjectLabel("Xhat");
      GO rowids_soln[nrows] = {0,2,4,5,7,9};
      Scalar data_soln[nrows] = {1,2,3,4,5,6};
      for( GO i = 0; i < nrows; ++i ){
        if( Xhat->getMap()->isNodeGlobalElement(rowids_soln[i]) ){
          Xhat->replaceGlobalValue(rowids_soln[i],0,data_soln[i]);
        }
      }

      // Check result of solve
      Array<Mag> xhatnorms(numVectors), xnorms(numVectors);
      Xhat->norm2(xhatnorms());
      X->norm2(xnorms());
      TEST_COMPARE_FLOATING_ARRAYS( xhatnorms, xnorms, 0.005 );
    } // end if numProcs = 2
  }

  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, ContgGID, SCALAR, LO, GO )
  {
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef ScalarTraits<SCALAR> ST;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;
    typedef typename ST::magnitudeType Mag;

    using Tpetra::global_size_t;
    using Teuchos::tuple;
    using Teuchos::RCP;
    using Teuchos::rcp;
    using Scalar = SCALAR;

    RCP<const Comm<int> > comm = Tpetra::getDefaultComm();

    const size_t myRank = comm->getRank();
    const GO numProcs = comm->getSize();

    // Unit test created for 2 processes
    if ( numProcs == 2 ) {

      // NOTE: Though test passes, Parmetis prints "***Cannot bisect a graph with 0 vertices!"
      const GO numVectors = 1;
      const GO nrows = 8;

      const GO numGlobalEntries = nrows;

      // Create contiguous Map
        Teuchos::Array<GO> elementList;
      if (false) {
        // This example: np 2 leads to GIDS with equal number of rows per proc,
        //  assuming even nrows
        const LO numLocalEntries = nrows / numProcs;
        const GO base = numLocalEntries*myRank;
        elementList.resize(numLocalEntries, 0);
        for ( LO k = 0; k < numLocalEntries; ++k ) {
          elementList[k] = base+k;
        }
      } else {
        // This example: np 2 leads to GIDS with all rows assigned to proc0, empty proc1
        const LO numLocalEntries = (myRank == 0 ? nrows : 0);
        elementList.resize(numLocalEntries, 0);
        for ( LO k = 0; k < numLocalEntries; ++k ) {
          elementList[k] = k;
        }
      }

      typedef Tpetra::Map<LO,GO> map_type;
      RCP< const map_type > map = rcp( new map_type(numGlobalEntries, elementList, 0, comm) );

      RCP<MAT> A = rcp( new MAT(map,3) ); // max of three entries in a row
      A->setObjectLabel("A");

      /*
       * We will solve a system with a known solution, for which we will be using
       * the following 2D Laplace matrix:
       */

      // Construct matrix
      if( myRank == 0 ){
        for ( GO k = 0; k < nrows; ++k ) {
          if (k == 0) {
            A->insertGlobalValues(k,tuple<GO>(k,k+1),tuple<Scalar>(2,-1));
          } else if (k == nrows-1) {
            A->insertGlobalValues(k,tuple<GO>(k-1,k), tuple<Scalar>(-1,2));
          } else {
            A->insertGlobalValues(k,tuple<GO>(k-1,k,k+1),tuple<Scalar>(-1,2,-1));
          }
        }
      }
      A->fillComplete();
      //{ RCP<Teuchos::FancyOStream> fancy = Teuchos::fancyOStream(rcpFromRef(std::cout)); A->describe(*fancy,Teuchos::VERB_EXTREME); }

      // Create X with random values
      RCP<MV> X = rcp(new MV(map,numVectors));
      X->setObjectLabel("X");
      X->randomize();
      //{ RCP<Teuchos::FancyOStream> fancy = Teuchos::fancyOStream(rcpFromRef(std::cout)); X->describe(*fancy,Teuchos::VERB_EXTREME); }

      /* Create B, use same GIDs
       *
       * Use RHS:
       *
       *  [[1]
       *   [0]
       *   [0]
       *    :
       *   [0]
       *   [0]
       *   [1]]
       */
      RCP<MV> B = rcp(new MV(map,numVectors));
      B->setObjectLabel("B");
      for( GO i = 0; i < nrows; ++i ){
        if( B->getMap()->isNodeGlobalElement(i) ){
          if (i == 0 || i == nrows-1) {
            B->replaceGlobalValue(i,0,Scalar(1));
          } else {
            B->replaceGlobalValue(i,0,Scalar(0));
          }
        }
      }

      // Create solver interface with Amesos2 factory method
      RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST", A, X, B);

      // Create a Teuchos::ParameterList to hold solver parameters
      solver->symbolicFactorization().numericFactorization().solve();
      //{ RCP<Teuchos::FancyOStream> fancy = Teuchos::fancyOStream(rcpFromRef(std::cout)); B->describe(*fancy,Teuchos::VERB_EXTREME); }
      //{ RCP<Teuchos::FancyOStream> fancy = Teuchos::fancyOStream(rcpFromRef(std::cout)); X->describe(*fancy,Teuchos::VERB_EXTREME); }


      /* Check the solution
       *
       * Should be:
       *
       *  [[1]
       *   [1]
       *   [1]
       *    :
       *   [1]
       *   [1]
       *   [1]]
       */
      // Solution Vector for later comparison
      RCP<MV> Xhat = rcp(new MV(map,numVectors));
      Xhat->setObjectLabel("Xhat");
      for( GO i = 0; i < nrows; ++i ){
        if( Xhat->getMap()->isNodeGlobalElement(i) ){
          Xhat->replaceGlobalValue(i,0,Scalar(1));
        }
      }

      // Check result of solve
      Array<Mag> xhatnorms(numVectors), xnorms(numVectors);
      Xhat->norm2(xhatnorms());
      X->norm2(xnorms());
      TEST_COMPARE_FLOATING_ARRAYS( xhatnorms, xnorms, 0.005 );
    } // end if numProcs = 2
  }


  /*
   * Solve a 1D Laplace system on a process grid set with nprow and npcol: one smaller than the communicator
   * (only some processes factor; the rest must still give the right solution and clean up), and one larger than
   * the communicator (falls back to the default grid over all processes).
   */
  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, ProcessGrid, SCALAR, LO, GO )
  {
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef ScalarTraits<SCALAR> ST;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;
    typedef typename ST::magnitudeType Mag;
    typedef Tpetra::Map<LO,GO,Node> map_type;
    using Teuchos::tuple;
    using Scalar = SCALAR;

    RCP<const Comm<int> > comm = Tpetra::getDefaultComm();
    const int numProcs = comm->getSize();
    const GO nrows = 40;
    RCP<const map_type> map = rcp( new map_type(nrows, 0, comm) );
    RCP<MAT> A = rcp( new MAT(map,3) );
    for ( GO k = map->getMinGlobalIndex(); k <= map->getMaxGlobalIndex(); ++k ) {
      if (k == 0) A->insertGlobalValues(k, tuple<GO>(k,k+1), tuple<Scalar>(2,-1));
      else if (k == nrows-1) A->insertGlobalValues(k, tuple<GO>(k-1,k), tuple<Scalar>(-1,2));
      else A->insertGlobalValues(k, tuple<GO>(k-1,k,k+1), tuple<Scalar>(-1,2,-1));
    }
    A->fillComplete();

    // B = A * ones, so the solution is all ones.
    RCP<MV> Xhat = rcp( new MV(map,1) );
    Xhat->putScalar(ST::one());
    RCP<MV> B = rcp( new MV(map,1) );
    A->apply(*Xhat, *B);

    // nprow x npcol: a single process (smaller than the communicator once numProcs > 1), and twice the
    // communicator size (larger than it).
    const int grids[2][2] = {{1, 1}, {2, numProcs}};
    for (const auto& g : grids) {
      RCP<MV> X = rcp( new MV(map,1) );
      RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST", A, X, B);
      Teuchos::ParameterList amesos2_params("Amesos2");
      amesos2_params.sublist("SuperLU_DIST").set("nprow", g[0]);
      amesos2_params.sublist("SuperLU_DIST").set("npcol", g[1]);
      TEST_NOTHROW( solver->setParameters(Teuchos::rcpFromRef(amesos2_params)) );
      solver->symbolicFactorization().numericFactorization().solve();

      Array<Mag> xhatnorms(1), xnorms(1);
      Xhat->norm2(xhatnorms());
      X->norm2(xnorms());
      out << "nprow x npcol = " << g[0] << " x " << g[1] << " on " << numProcs << " processes" << std::endl;
      TEST_COMPARE_FLOATING_ARRAYS( xhatnorms, xnorms, 0.005 );
    }
  }


  /*
   * The process grid cannot change once the solver has factored on it: setting a different nprow and npcol
   * afterwards throws, while setting the same ones again is allowed and the solver still solves correctly.
   */
  TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL( Superludist, ProcessGridFixedAfterFactor, SCALAR, LO, GO )
  {
    typedef CrsMatrix<SCALAR,LO,GO,Node> MAT;
    typedef ScalarTraits<SCALAR> ST;
    typedef MultiVector<SCALAR,LO,GO,Node> MV;
    typedef typename ST::magnitudeType Mag;
    typedef Tpetra::Map<LO,GO,Node> map_type;
    using Teuchos::tuple;
    using Scalar = SCALAR;

    RCP<const Comm<int> > comm = Tpetra::getDefaultComm();
    const int numProcs = comm->getSize();
    const GO nrows = 40;
    RCP<const map_type> map = rcp( new map_type(nrows, 0, comm) );
    RCP<MAT> A = rcp( new MAT(map,3) );
    for ( GO k = map->getMinGlobalIndex(); k <= map->getMaxGlobalIndex(); ++k ) {
      if (k == 0) A->insertGlobalValues(k, tuple<GO>(k,k+1), tuple<Scalar>(2,-1));
      else if (k == nrows-1) A->insertGlobalValues(k, tuple<GO>(k-1,k), tuple<Scalar>(-1,2));
      else A->insertGlobalValues(k, tuple<GO>(k-1,k,k+1), tuple<Scalar>(-1,2,-1));
    }
    A->fillComplete();

    RCP<MV> Xhat = rcp( new MV(map,1) );
    Xhat->putScalar(ST::one());
    RCP<MV> B = rcp( new MV(map,1) );
    A->apply(*Xhat, *B);
    RCP<MV> X = rcp( new MV(map,1) );

    // Factor on a 1 x 1 grid.
    RCP<Amesos2::Solver<MAT,MV> > solver = Amesos2::create<MAT,MV>("SuperLU_DIST", A, X, B);
    Teuchos::ParameterList small_grid("Amesos2");
    small_grid.sublist("SuperLU_DIST").set("nprow", 1);
    small_grid.sublist("SuperLU_DIST").set("npcol", 1);
    TEST_NOTHROW( solver->setParameters(Teuchos::rcpFromRef(small_grid)) );
    solver->symbolicFactorization().numericFactorization().solve();

    // On one process every grid is 1 x 1, so only a larger communicator can ask for a different grid.
    if (numProcs > 1) {
      Teuchos::ParameterList default_grid("Amesos2");
      default_grid.sublist("SuperLU_DIST").set("nprow", 1);
      default_grid.sublist("SuperLU_DIST").set("npcol", numProcs);
      TEST_THROW( solver->setParameters(Teuchos::rcpFromRef(default_grid)), std::invalid_argument );
    }
    TEST_NOTHROW( solver->setParameters(Teuchos::rcpFromRef(small_grid)) );

    X->putScalar(ST::zero());
    solver->solve();
    Array<Mag> xhatnorms(1), xnorms(1);
    Xhat->norm2(xhatnorms());
    X->norm2(xnorms());
    TEST_COMPARE_FLOATING_ARRAYS( xhatnorms, xnorms, 0.005 );
  }


  /*
   * Instantiations
   */
#ifdef HAVE_TEUCHOS_COMPLEX
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_SCALAR(LO, GO, SCALAR)        \
  typedef std::complex<SCALAR>  Complex##SCALAR;                        \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, Initialization, Complex##SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, SymbolicFactorization, Complex##SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, NumericFactorization, Complex##SCALAR, LO, GO ) \

#  ifdef HAVE_TPETRA_INST_COMPLEX_FLOAT
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_FLOAT(LO, GO) \
  UNIT_TEST_GROUP_ORDINAL_COMPLEX_SCALAR(LO, GO, float)
#  else
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_FLOAT(LO, GO)
#  endif

#  ifdef HAVE_TPETRA_INST_COMPLEX_DOUBLE
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_DOUBLE(LO, GO)        \
  UNIT_TEST_GROUP_ORDINAL_COMPLEX_SCALAR(LO, GO, double)
#  else
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_DOUBLE(LO, GO)
#  endif

#else  // !(defined HAVE_TEUCHOS_COMPLEX
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_FLOAT(LO, GO)
#  define UNIT_TEST_GROUP_ORDINAL_COMPLEX_DOUBLE(LO, GO)
#endif

#ifdef HAVE_TPETRA_INST_FLOAT
#  define UNIT_TEST_GROUP_ORDINAL_FLOAT( LO, GO )       \
  UNIT_TEST_GROUP_ORDINAL_SCALAR( LO, GO, float )
#else
#  define UNIT_TEST_GROUP_ORDINAL_FLOAT( LO, GO )
#endif
#ifdef HAVE_TPETRA_INST_DOUBLE
#  define UNIT_TEST_GROUP_ORDINAL_DOUBLE( LO, GO )      \
  UNIT_TEST_GROUP_ORDINAL_SCALAR( LO, GO, double )
#else
#  define UNIT_TEST_GROUP_ORDINAL_DOUBLE( LO, GO )
#endif

  // Uncomment this for really fast development cycles but make sure to comment
  // it back again before checking in so that we can test all the types.
  // #define FAST_DEVELOPMENT_UNIT_TEST_BUILD

#define UNIT_TEST_GROUP_ORDINAL_SCALAR( LO, GO, SCALAR )                \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, Initialization, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, SymbolicFactorization, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, NumericFactorization, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, NonContgGID, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, ContgGID, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, ProcessGrid, SCALAR, LO, GO ) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT( Superludist, ProcessGridFixedAfterFactor, SCALAR, LO, GO ) \

#define UNIT_TEST_GROUP_ORDINAL( ORDINAL )              \
  UNIT_TEST_GROUP_ORDINAL_ORDINAL( ORDINAL, ORDINAL )

#ifdef FAST_DEVELOPMENT_UNIT_TEST_BUILD
#  define UNIT_TEST_GROUP_ORDINAL_ORDINAL( LO, GO )     \
  UNIT_TEST_GROUP_ORDINAL_SCALAR( LO, GO, double)       \
  UNIT_TEST_GROUP_ORDINAL(int)
  UNIT_TEST_GROUP_ORDINAL_COMPLEX(LO,GO,float)

#else // not FAST_DEVELOPMENT_UNIT_TEST_BUILD

#  define UNIT_TEST_GROUP_ORDINAL_ORDINAL( LO, GO )     \
  UNIT_TEST_GROUP_ORDINAL_FLOAT(LO, GO)                 \
  UNIT_TEST_GROUP_ORDINAL_DOUBLE(LO, GO)                \
  UNIT_TEST_GROUP_ORDINAL_COMPLEX_FLOAT(LO,GO)          \
  UNIT_TEST_GROUP_ORDINAL_COMPLEX_DOUBLE(LO,GO)

  //Add JDB (10-19-215)
#ifndef HAVE_AMESOS2_EXPLICIT_INSTANTIATION
  UNIT_TEST_GROUP_ORDINAL(int)
  typedef long int LongInt;
  UNIT_TEST_GROUP_ORDINAL_ORDINAL( int, LongInt )
  #ifdef HAVE_TPETRA_INT_LONG_LONG
  typedef long long int LongLongInt;
  UNIT_TEST_GROUP_ORDINAL_ORDINAL( int, LongLongInt )
  #endif
#else  //ETI
  #ifdef HAVE_TPETRA_INST_INT_INT
  UNIT_TEST_GROUP_ORDINAL(int)
  #endif
  #ifdef HAVE_TPETRA_INST_INT_LONG
  typedef long int LongInt;
  UNIT_TEST_GROUP_ORDINAL_ORDINAL(int,LongInt)
  #endif
  #ifdef HAVE_TPETRA_INST_INT_LONG_LONG
  typedef long long int LongLongInt;
  UNIT_TEST_GROUP_ORDINAL_ORDINAL(int,LongLongInt)
  #endif
#endif  // EXPL-INST

#endif // FAST_DEVELOPMENT_UNIT_TEST_BUILD

} // end anonymous namespace
