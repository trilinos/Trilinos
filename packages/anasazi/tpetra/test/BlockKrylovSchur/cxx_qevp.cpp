// @HEADER
// *****************************************************************************
//                 Anasazi: Block Eigensolvers Package
//
// Copyright 2004 NTESS and the Anasazi contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER
//  This example computes the eigenvalues of smallest magnitude of a quadratic
//  eigenvalue problem
//     M x \lambda^2 + C x \lambda + K x = 0
//  where M and K are symmetric and positive definite and C is skew-symmetric.
//  This is known as a gyroscopic quadratic eigenvalue problem. 
//  This test reads a linearized version of this problem, using the linearization
//    A = [M  0]    B = [0 M]
//        [0 -K]        [M C]
//  and solves it using shift-invert BKS:
//   Op = inv(A) B
//  where inv(A) is provided by an Amesos2 direct sparse factorization.
//  This test illustrates a few issues:
//     1) A shortcoming in BKSSolMgr which assumed that the dominant eigenpairs
//        were converged, instead of querying the StatusTest to see which pairs
//        are in fact converged. This resulted in unconverged pairs being returned
//        to the caller.
//     2) Some issues sorting the Schur form, presumably due to the Ritz values for
//        the included problem not being well separated.
//  For simplicity (and due to its small size: 536 x 536), this problem is run only in 
//  serial. For a parallel build, only proc 0 does anything.

#include "AnasaziConfigDefs.hpp"
#include "AnasaziBlockKrylovSchurSolMgr.hpp"
#include "AnasaziBasicEigenproblem.hpp"
#include "AnasaziTpetraAdapter.hpp"

#include <Amesos2.hpp>
#include <Teuchos_CommandLineProcessor.hpp>

#include <Tpetra_Core.hpp>
#include <Tpetra_CrsMatrix.hpp>

// I/O for Harwell-Boeing files
#include <Tpetra_MatrixIO.hpp>

using Tpetra::CrsMatrix;
using Tpetra::MultiVector;
using Tpetra::Vector;
using Tpetra::Map;
using std::vector;
using std::cout;
using std::endl;
using std::string;
using Teuchos::RCP;
using Teuchos::rcp;

// ****************************************************************************
// Class:  Amesos2GenOp
// Purpose:  Applies A^{-1}*B*X = Y or A^{-T}*B*X = Y where A is an Amesos2 solver
//           and B is an Tpetra::Operator.  Class supports Tpetra::Operator interface.
// Date: Jan 9, 2006
// Author:  Heidi K. Thornquist
// ****************************************************************************

class Amesos2GenOp : public virtual Tpetra::Operator<double>
{
public:
  // Default constructor
  Amesos2GenOp () = delete;
 
  // Copy constructor
  Amesos2GenOp ( const Amesos2GenOp& genOp ) = delete;

  // Basic constructor
  Amesos2GenOp( RCP<Amesos2::Solver<CrsMatrix<double>,MultiVector<double> > >& solver,
                const RCP<Tpetra::Operator<double> >& massMtx,
                bool useTranspose = false );
  // Destructor
  ~Amesos2GenOp() {};
 
  //! Whether this operator supports applying the transpose or conjugate transpose.
  bool hasTransposeApply() const { return true; }

  //! Whether this operator can return its diagonal.
  bool hasDiagonal() const { return false; }

  //! Get the diagonal of the operator, if that can be provided.
  void getLocalDiagCopy ( Vector<double>& diag) const {}

  //! Compute the operator-multivector application using Tpetra objects
  void apply (const Tpetra::MultiVector<double>& X, Tpetra::MultiVector<double>& Y,
              Teuchos::ETransp mode=Teuchos::NO_TRANS, double alpha=Teuchos::ScalarTraits<double>::one(),
              double beta=Teuchos::ScalarTraits<double>::zero()) const;

  //! The map associated with the domain of this operator.
  Teuchos::RCP< const Map<> > getDomainMap () const { return massMtx_->getDomainMap(); }

  //! The map associated with the range of this operator.
  Teuchos::RCP< const Map<> > getRangeMap () const { return massMtx_->getRangeMap(); }
 
private:  

  bool useTranspose_;
  RCP<Amesos2::Solver<CrsMatrix<double>,MultiVector<double> > > solver_;
  RCP<Tpetra::Operator<double> > massMtx_;
  
};

// ****************************************************************************
// BEGIN MAIN ROUTINE
// ****************************************************************************

int main(int argc, char *argv[]) {

  Tpetra::ScopeGuard tpetraScope (&argc, &argv);

  RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm ();
  const int MyPID = comm->getRank ();

  bool run_me = (MyPID == 0);
  bool testFailed = false;

  try {
    // useful typedefs
    typedef double                              ST;
    typedef Teuchos::ScalarTraits<ST>          STT;
    typedef STT::magnitudeType                  MT;
    typedef Teuchos::ScalarTraits<MT>          MTT;
    typedef Tpetra::MultiVector<ST>             MV;
    typedef Tpetra::CrsMatrix<ST>              MAT;
    typedef Tpetra::Operator<ST>                OP;
    typedef Anasazi::MultiVecTraits<ST,MV>     MVT;
    typedef Anasazi::OperatorTraits<ST,MV,OP>  OPT;

    // parse here, so everyone knows about failure
    bool verbose    = false;
    bool debug      = false;
    std::string k_filename = "linearized_qevp_A.hb";
    std::string m_filename = "linearized_qevp_B.hb";
    int blockSize   = 1;
    int numBlocks   = 50;
    int nev         = 10;
    int maxRestarts = 0;
    int extraBlocks = 0;
    int stepSize    = 1;
    int numPrint    = 536;
    MT  tol = 1e-8;
    Teuchos::CommandLineProcessor cmdp(true,true);
    cmdp.setOption("verbose","quiet",&verbose,"Print messages and results.");
    cmdp.setOption("debug","normal",&debug,"Print debugging information.");
    cmdp.setOption("A-filename",&k_filename,"Filename and path of the stiffness matrix.");
    cmdp.setOption("B-filename",&m_filename,"Filename and path of the mass matrix.");
    cmdp.setOption("extra-blocks",&extraBlocks,"Extra blocks to keep on a restart.");
    cmdp.setOption("block-size",&blockSize,"Block size.");
    cmdp.setOption("num-blocks",&numBlocks,"Number of blocks in Krylov basis.");
    cmdp.setOption("step-size",&stepSize,"Step size.");
    cmdp.setOption("nev",&nev,"Number of eigenvalues to compute.");
    cmdp.setOption("num-restarts",&maxRestarts,"Maximum number of restarts.");
    cmdp.setOption("tol",&tol,"Convergence tolerance.");
    cmdp.setOption("num-print",&numPrint,"Number of Ritz values to print.");
    // parse() will throw an exception on error
    cmdp.parse(argc,argv);

    // Get the stiffness and mass matrices
    RCP<MAT> A, B;
    Tpetra::Utils::readHBMatrix( k_filename, comm, A );
    Tpetra::Utils::readHBMatrix( m_filename, comm, B );
    //
    // *******************************************************
    // Set up Amesos2 direct solver for inner iteration
    // *******************************************************
    //
    // Create Amesos2 factory and solver for solving "Kx = b" using a direct factorization
    RCP<Amesos2::Solver<MAT,MV> > AmesosSolver = Amesos2::create<MAT,MV>("klu2", A);

    // The Amesos2GenOp class assumes that the symbolic/numeric factorizations have already
    // been performed on the linear problem.
    AmesosSolver->symbolicFactorization();
    AmesosSolver->numericFactorization();

    //
    // ************************************
    // Start the block Arnoldi iteration
    // ************************************
    //
    //  Variables used for the Block Arnoldi Method
    //
    int verbosity = Anasazi::Errors + Anasazi::Warnings + Anasazi::FinalSummary;
    if (verbose) {
      verbosity += Anasazi::IterationDetails;
    }
    if (debug) {
      verbosity += Anasazi::Debug;
    }
    //
    // Create parameter list to pass into solver
    //
    Teuchos::ParameterList MyPL;
    MyPL.set( "Verbosity", verbosity );
    MyPL.set( "Which", "LM" );
    MyPL.set( "Block Size", blockSize );
    MyPL.set( "Num Blocks", numBlocks );
    MyPL.set( "Maximum Restarts", maxRestarts );
    MyPL.set( "Convergence Tolerance", tol );
    MyPL.set( "Step Size", stepSize );
    MyPL.set( "Extra NEV Blocks", extraBlocks );
    MyPL.set( "Print Number of Ritz Values", numPrint );

    // Create a MultiVector for an initial vector to start the solver.
    // Note:  This needs to have the same number of columns as the blocksize.
    RCP<MV> ivec = rcp( new MV(A->getRowMap(), blockSize) );
    // MVT::MvRandom( *ivec ); // FINISH: put this back in
    MVT::MvInit(*ivec,1.0);

    // Create the Tpetra::Operator for the spectral transformation using the Amesos2 direct solver.
    RCP<Amesos2GenOp> Aop = rcp( new Amesos2GenOp(AmesosSolver, B) );

    // standard inner product; B is not symmetric positive definite, and Op has no symmetry.
    RCP<Anasazi::BasicEigenproblem<ST,MV,OP> > MyProblem = 
      rcp( new Anasazi::BasicEigenproblem<ST,MV,OP>(Aop, ivec) );
    MyProblem->setHermitian(false);
    MyProblem->setNEV( nev );
    // Inform the eigenproblem that you are finished passing it information
    TEUCHOS_TEST_FOR_EXCEPTION( MyProblem->setProblem() != true, 
                        std::runtime_error, "Anasazi::BasicEigenproblem::setProblem() returned with error.");

    // Initialize the Block Arnoldi solver
    Anasazi::BlockKrylovSchurSolMgr<ST,MV,OP> MySolverMgr(MyProblem, MyPL);

    // Solve the problem to the specified tolerances or length
    Anasazi::ReturnType returnCode = MySolverMgr.solve();

    // Get the eigenvalues and eigenvectors from the eigenproblem
    Anasazi::Eigensolution<ST,MV> sol = MyProblem->getSolution();
    vector<Anasazi::Value<ST> > evals = sol.Evals;
    RCP<MV> evecs = sol.Evecs;
    vector<int> index = sol.index;
    int numev = sol.numVecs;

    if (MyPID == 0)
    {
      if (returnCode != Anasazi::Converged) {
        cout << "Anasazi::EigensolverMgr::solve() returned unconverged, computing " << numev << " of " << nev << endl;
      }
      else {
        cout << "Anasazi::EigensolverMgr::solve() returned converged, computing " << numev << " of " << nev << endl;
      }
    }

    if (numev > 0) {
      // Compute residuals.
      Teuchos::LAPACK<int,MT> lapack;
      vector<MT> normA(numev);

      // Back-transform the eigenvalues
      for (int i=0; i<numev; ++i) {
        MT mag2 = lapack.LAPY2(evals[i].realpart,evals[i].imagpart);
        mag2 = mag2*mag2;
        evals[i].realpart /=   mag2;
        evals[i].imagpart /= (-mag2);
      }

      // The problem is non-Hermitian.
      vector<int> curind(1);
      vector<MT> resnorm(1), tempnrm(1);
      Teuchos::RCP<const MV> Av_r, Av_i, Bv_r, Bv_i;
      MV Aevec(A->getRowMap(),numev), Bevec(A->getRowMap(),numev), res(A->getRowMap(),1);

      // Compute A*evecs, B*evecs
      OPT::Apply( *A, *evecs, Aevec );
      OPT::Apply( *B, *evecs, Bevec );

      for (int i=0; i<numev;) {
        if (index[i]==0) {
          // Get views of the real part of A*evec,B*evec
          curind[0] = i;
          Av_r = MVT::CloneView( Aevec, curind );
          Bv_r = MVT::CloneView( Bevec, curind );

          // Compute set res = lambda*B*evec - A*evec
          // eigenvalue and eigenvector are both real
          MVT::MvAddMv(evals[i].realpart,*Bv_r,-1.0,*Av_r,res);

          // Compute the norm of the residual and increment counter
          MVT::MvNorm( res, resnorm );
          // Scale the residual
          normA[i] = resnorm[0];
          MT mag = MTT::magnitude(evals[i].realpart);
          if ( mag > MTT::one() ) {
            normA[i] /= mag;
          }
          // done with this eigenvector
          i++;
        } else {
          // Get a copy of A*evec, B*evec
          curind[0] = i;
          Av_r = MVT::CloneCopy( Aevec, curind );
          Bv_r = MVT::CloneView( Bevec, curind );
          // Get the imaginary part of A*evec,B*evec
          curind[0] = i+1;
          Av_i = MVT::CloneCopy( Aevec, curind );
          Bv_i = MVT::CloneView( Bevec, curind );
          // grab temp copies of the eigenvalue
          MT l_r = evals[i].realpart,
             l_i = evals[i].imagpart;

          // Compute real part of B*evec*lambda - A*evec
          // B is real
          //   evec =   evec_r +   evec_i*i
          // lambda = lambda_r + lambda_i*i
          // 
          // evec*lambda = evec_r*lambda_r - evec_i*lambda_i + evec_r*lambda_i*i + evec_i*lambda_r*i
          //
          // res = B*evec*lambda - A*evec
          //     = B*(evec_r*lambda_r - evec_i*lambda_i + evec_r*lambda_i*i + evec_i*lambda_r*i) - A*evec_r - A*evec_i*i
          //     = (B*evec_r*lambda_r - B*evec_i*lambda_i - A*evec_r) + (B*evec_r*lambda_i + B*evec_i*lambda_r - A*evec_i)*i
          // real(res) = B*evec_r*lambda_r - B*evec_i*lambda_i - A*evec_r
          // imag(res) = B*evec_r*lambda_i + B*evec_i*lambda_r - A*evec_i

          // compute real part of residual and its norm
          MVT::MvAddMv(l_r,*Bv_r, -l_i,*Bv_i, res);
          MVT::MvAddMv(MTT::one(),res, -MTT::one(),*Av_r, res);
          MVT::MvNorm(res,tempnrm);
          // compute imag part of residual and its norm
          MVT::MvAddMv(l_i,*Bv_r, l_r,*Bv_i, res);
          MVT::MvAddMv(MTT::one(),res, -MTT::one(),*Av_i, res);
          MVT::MvNorm(res,resnorm);

          // Compute the norms and scale by magnitude of eigenvalue
          normA[i] = lapack.LAPY2( tempnrm[0], resnorm[0] );
          MT mag = lapack.LAPY2(evals[i].realpart, evals[i].imagpart);
          if (mag > MTT::one()) {
            normA[i] /= mag;
          }
          normA[i+1] = normA[i];
          // done with this conjugate pair
          i=i+2;
        }
      }

      // Output computed eigenvalues and their direct residuals
      if (MyPID == 0) {
        cout.setf(std::ios_base::right, std::ios_base::adjustfield);        
        cout<<endl<< "Actual Residuals"<<endl;
        cout<< std::setw(16) << "Real Part"
            << std::setw(16) << "Imag Part"
            << std::setw(20) << "Direct Residual"<< endl;
        cout<<"-----------------------------------------------------------"<<endl;
        for (int j=0; j<numev; j++) {
          cout<< std::setw(16) << evals[j].realpart 
              << std::setw(16) << evals[j].imagpart 
              << std::setw(20) << normA[j] << endl;
          if (normA[j] > tol) {
            testFailed = true;
          }  
        }  
        cout<<"-----------------------------------------------------------"<<endl;
      }
    }
  }
  catch (std::exception &e) {
    cout << "Caught exception: " << endl << e.what() << endl;
    testFailed = true;
  }

  if (MyPID == 0) {
    if (testFailed) {
      cout << "End Result: TEST FAILED" << endl;
    }
    else {
      cout << "End Result: TEST PASSED" << endl;
    }
  }
  return 0;
}

// ****************************************************************************
// Class:  Amesos2GenOp
// Purpose:  Applies A^{-1}*B*X = Y or A^{-T}*B*X = Y where A is an Amesos2 solver
//           and B is an Tpetra::Operator.  Class supports Tpetra::Operator interface.
// Date: Jan 9, 2006
// Author:  Heidi K. Thornquist
// ****************************************************************************

Amesos2GenOp::Amesos2GenOp( RCP<Amesos2::Solver<CrsMatrix<double>,MultiVector<double> > >& solver,
                            const RCP<Tpetra::Operator<double> >& massMtx,
                            bool useTranspose )
  : useTranspose_(useTranspose),
    solver_(solver),
    massMtx_(massMtx)
{}

void 
Amesos2GenOp::apply (const Tpetra::MultiVector<double>& X, Tpetra::MultiVector<double>& Y,
                     Teuchos::ETransp mode, double alpha, double beta) const
{
  if (!useTranspose_) {
    
    // Storage for M*X
    Tpetra::MultiVector<double> MX(X.getMap(),X.getNumVectors());
    
    // Apply M*X
    massMtx_->apply(X, MX);
    Y.putScalar(Teuchos::ScalarTraits<double>::zero());
    
    // Solve the linear system A*Y = MX
    solver_->solve(&Y, &MX);
  }
  else {
    // Storage for A^{-T}*X
    Tpetra::MultiVector<double> ATX(X.getMap(),X.getNumVectors());
   
    Teuchos::ParameterList amesos2_params("Amesos2");
    amesos2_params.set("Transpose", true);
    solver_->setParameters( rcpFromRef(amesos2_params) ); 

    // Solve the linear system A^T*Y = X 
    solver_->solve(&ATX, &X);
    
    // Apply M*ATX
    massMtx_->apply(ATX, Y, Teuchos::TRANS);
  }
}
