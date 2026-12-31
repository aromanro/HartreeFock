# Reusable numerical target, also consumed by dmrgqc via add_subdirectory().
if(NOT MSVC)
  message(FATAL_ERROR "HartreeFock numerical sources currently include MFC. Use MSVC with MFC installed.")
endif()
set(EIGEN3_INCLUDE_DIR "" CACHE PATH "Directory containing Eigen/Core")
if(EIGEN3_INCLUDE_DIR)
  if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Core")
    message(FATAL_ERROR "EIGEN3_INCLUDE_DIR must contain Eigen/Core")
  endif()
elseif(NOT TARGET Eigen3::Eigen)
  find_package(Eigen3 5 CONFIG REQUIRED)
endif()

set(CMAKE_MFC_FLAG 2)
add_library(hartreefock_numerics STATIC
  GaussianDerivatives.cpp
  HFDerivatives.cpp
  MP2Dipole.cpp
  CISGeometry.cpp
  CISRoots.cpp
  TDHFDavidson.cpp
  Relativity.cpp
  SpinInteraction.cpp
  EnergySurface.cpp
  GeometryOptimizer.cpp
  Vibrations.cpp
  HermanWallis.cpp
  AnharmonicField.cpp
  Anharmonic.cpp
  CoupledRotation.cpp
  CoupledLinear.cpp
  LinearRovibrational.cpp
  InfraredMeasurement.cpp
  CO2Collisions.cpp
  WaterField.cpp
  WaterRotation.cpp
  WaterCoupling.cpp
  WaterCollisions.cpp
  CollisionParameters.cpp
  MolecularCollisions.cpp
  InfraredPoles.cpp
  SurfaceJobs.cpp
  IsotopicField.cpp
  Vibronic.cpp
  RadialDVR.cpp
  Relaxation.cpp
  Phosphorescence.cpp
  PropertyJob.cpp
  Atom.cpp
  Basis.cpp
  BoysFunction.cpp
  BoysFunctions.cpp
  ChemUtils.cpp
  Coefficients.cpp
  ContractedGaussianOrbital.cpp
  GaussianKinetic.cpp
  GaussianMoment.cpp
  GaussianNuclear.cpp
  GaussianOrbital.cpp
  GaussianOverlap.cpp
  GaussianTwoElectrons.cpp
  HartreeFockAlgorithm.cpp
  SCFStability.cpp
  IntegralsRepository.cpp
  MathUtils.cpp
  Molecule.cpp
  PrimitiveShell.cpp
  QuantumMatrix.cpp
  QuantumNumbers.cpp
  RestrictedHartreeFock.cpp
  RestrictedCCSD.cpp
  RestrictedCCSDTriples.cpp
  RestrictedCCSD_F.cpp
  RestrictedCCSD_W.cpp
  RestrictedConfigurationIInteractionSingles.cpp
  SpinOrbitalsElectronElectronIntegralsRepository.cpp
  UnrestrictedHartreeFock.cpp
  UnrestrictedConfigurationInteractionSingles.cpp
  ElectronicSpectrum.cpp
  DipoleResponse.cpp
  DirectTDHF.cpp
  CIIntegrals.cpp
  CASPT2.cpp
  MRPT2Contract.cpp
  MRPT2Solver.cpp
  NEVPT2.cpp
  MRPT2Space.cpp
  MRPT2Integrals.cpp
  MRPT2.cpp
  CISelective.cpp
  CISolver.cpp
  CIDirect.cpp
  CASSCF.cpp
  CITracking.cpp
  CIDensity.cpp
  CI.cpp
  CCSpace.cpp
  CCEquations.cpp
  SpinOrbitalCCSD.cpp
  EOMCCSD.cpp
  EOMDavidson.cpp
  EOMTriples.cpp
  BiorthogonalTransition.cpp
  SpinProjectedTransition.cpp
  NOCIKernel.cpp
  NOCI.cpp
  OccupationTracking.cpp
  CISInitialGuess.cpp
  DeltaSCF.cpp
  PostHF.cpp
)
add_library(HartreeFock::Numerics ALIAS hartreefock_numerics)
target_compile_features(hartreefock_numerics PUBLIC cxx_std_20)
target_include_directories(hartreefock_numerics PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
if(EIGEN3_INCLUDE_DIR)
  target_include_directories(hartreefock_numerics SYSTEM PUBLIC "${EIGEN3_INCLUDE_DIR}")
else()
  target_link_libraries(hartreefock_numerics PUBLIC Eigen3::Eigen)
endif()
target_compile_definitions(hartreefock_numerics PRIVATE _AFXDLL UNICODE _UNICODE)
target_compile_options(hartreefock_numerics PUBLIC /bigobj /FC)
if(CMAKE_SIZEOF_VOID_P EQUAL 8)
  # Propagate AVX2 to clients: Eigen's allocator/alignment ABI must match.
  target_compile_options(hartreefock_numerics PUBLIC /arch:AVX2)
endif()

if(BUILD_TESTING)
  # Benchmarks are opt-in. Consumers can also copy the numerical library
  # without the sibling tests directory.
  set(benchmark_dir "${CMAKE_CURRENT_SOURCE_DIR}/../tests/dl_benchmark")
  if(EXISTS "${benchmark_dir}/benchmark.cpp")
    add_executable(hartreefock_dl_benchmark EXCLUDE_FROM_ALL "${benchmark_dir}/benchmark.cpp")
    target_link_libraries(hartreefock_dl_benchmark PRIVATE HartreeFock::Numerics Psapi)
  endif()
  foreach(benchmark IN ITEMS electronic_scale eom_scale)
    if(EXISTS "${benchmark_dir}/${benchmark}.cpp")
      add_executable(hartreefock_${benchmark} EXCLUDE_FROM_ALL "${benchmark_dir}/${benchmark}.cpp")
      target_link_libraries(hartreefock_${benchmark} PRIVATE HartreeFock::Numerics)
    endif()
  endforeach()
  add_executable(hartreefock_boundary_tests
    NumericsBoundaryTests.cpp
    DipoleResponseTests.cpp
    CITests.cpp
    CIBenchmark.cpp
    MRPT2Tests.cpp
    GaussianDerivativeTests.cpp
    HFDerivativeTests.cpp
    SphericalTests.cpp
    SphericalDerivativeTests.cpp
    SurfaceParallelTests.cpp
    StructureTests.cpp
    Tests.cpp
    MP2DipoleTests.cpp
    RelativityTests.cpp
    VibrationTests.cpp
    RotorSpinTests.cpp
    RotorModelTests.cpp
    LinearRovibrationalTests.cpp
    InfraredMeasurementTests.cpp
    CO2CollisionTests.cpp
    WaterRotationTests.cpp
    WaterCollisionTests.cpp
    CollisionParameterTests.cpp
    MolecularCollisionTests.cpp
    MultipoleRotorTests.cpp
    IsotopicFieldTests.cpp
    RadialFitTests.cpp
    AnharmonicTests.cpp
    AnharmonicFieldTests.cpp
    EmissionTests.cpp
    PropertyJobTests.cpp
    PhosphorescenceTests.cpp
  )
  target_compile_definitions(hartreefock_boundary_tests PRIVATE _AFXDLL UNICODE _UNICODE)
  target_link_libraries(hartreefock_boundary_tests PRIVATE HartreeFock::Numerics)
  add_test(NAME hartreefock_polarizability
    COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --polarizability)
  foreach(group IN ITEMS gaussian spherical response structure large-basis soc vibrations anharmonic emission properties phosphorescence)
    add_test(NAME hartreefock_${group}
      COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --${group})
    set_tests_properties(hartreefock_${group} PROPERTIES LABELS phase5)
  endforeach()
  add_test(NAME hartreefock_boundary COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt")
  add_test(NAME hartreefock_hydrogen_et COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --hydrogen-et)
  add_test(NAME hartreefock_ci COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --ci)
  add_test(NAME hartreefock_mrpt2 COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --mrpt2)
  add_test(NAME hartreefock_eom_chplus COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --eom-chplus)
  add_test(NAME hartreefock_noci_water COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --noci-water)
  add_test(NAME hartreefock_noci_water_spherical COMMAND hartreefock_boundary_tests "${CMAKE_CURRENT_SOURCE_DIR}/sto3g.txt" --noci-water --spherical)
endif()
