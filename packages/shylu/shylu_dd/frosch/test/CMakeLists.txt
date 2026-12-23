ADD_SUBDIRECTORIES(
    Import_Tpetra
    InterfacePartitionOfUnity
    InterfaceSets
    LocalPartitionOfUnityBasis
    OverlapLayers
    OverlapStrategies
    SolverFactory
)

IF(ShyLU_DDFROSch_ENABLE_Belos AND Kokkos_ENABLE_SERIAL AND ShyLU_DDFROSch_ENABLE_Stratimikos AND ShyLU_DDFROSch_ENABLE_Thyra)
ADD_SUBDIRECTORIES(
    Gathering
    Overlap
    Thyra_Xpetra_Elasticity
    Thyra_Xpetra_Laplace
)
IF(Amesos2_ENABLE_KLU2)
    ADD_SUBDIRECTORIES(DirichletBoundaryDetection)
ENDIF()
ENDIF()

