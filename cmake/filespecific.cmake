#This file contains specific compiler flags for
#individual files and compilers
#E.G. it is used to switch of optimization for some files
#The compiler flags are added at the end and hence can be used
#to overwrite previous settings


if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/vgen_coulomb.F90 PROPERTIES COMPILE_FLAGS -O0)
   #gfortran 15.2 on arm64 miscompiles the matching coefficients when the loop
   #vectorizer is active, which corrupts the LO parts of the H and S matrices
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/eigen/hsmt_ab.F90 PROPERTIES COMPILE_FLAGS -fno-tree-vectorize)
endif()

if (CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
   #set_source_files_properties(io/eig66_mpi.F90 PROPERTIES COMPILE_FLAGS -O0)
   #set_source_files_properties(cdn/pwden.F90 PROPERTIES COMPILE_FLAGS -O0)
   #set_source_files_properties(eigen/apws.F90 PROPERTIES COMPILE_FLAGS -O0)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/libraries/juDFT/time.F90 PROPERTIES COMPILE_FLAGS -O0)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/io/eig66_mpi.F90 PROPERTIES COMPILE_FLAGS -g0)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/mt_tofrom_grid.F90 PROPERTIES COMPILE_FLAGS -O1)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/psqpw.F90 PROPERTIES COMPILE_FLAGS -O1)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/propcalc/dos/types_dmdos.F90 PROPERTIES COMPILE_FLAGS -O0)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/mpmom.F90 PROPERTIES COMPILE_FLAGS -O1)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/cdn/cdnovlp.F90 PROPERTIES COMPILE_FLAGS -O1)
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/dfpt/dfpt_interpolation.F90 PROPERTIES COMPILE_FLAGS -O1)

   #types_fftGrid.f90: ifx 2025.3 to at least 2026.3 miscompile its vectorized
   #scatter loops for AVX2, which yields a wrong interstitial charge in pwden
   set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/types/types_fftGrid.f90 PROPERTIES COMPILE_FLAGS -O1)
   
   if (CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "14.1.0.0")
      set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/vmtxcg.F90 PROPERTIES COMPILE_FLAGS -no-openmp)
   endif()
endif()

if (CMAKE_Fortran_COMPILER_ID MATCHES "PGI")
set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/vgen/mkgylm.f90 PROPERTIES COMPILE_FLAGS "-O0 -Mvect=nosimd")
set_source_files_properties(${CMAKE_SOURCE_DIR}/src/fleur/eigen/hsmt_nonsph.F90 PROPERTIES COMPILE_FLAGS "-O1 -Mvect=nosimd -nomp")
endif()
