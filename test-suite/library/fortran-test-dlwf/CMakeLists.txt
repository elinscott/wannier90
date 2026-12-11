cmake_minimum_required(VERSION 3.25...3.29)
project(w90_library_dlwf_getters LANGUAGES Fortran)

find_package(Wannier90 REQUIRED)
find_package(MPI REQUIRED COMPONENTS Fortran)

add_executable(dlwf_getters dlwf_getters.f90)
target_link_libraries(dlwf_getters PRIVATE Wannier90::wannier90 MPI::MPI_Fortran)

# inputs shared with the library/fortran demo
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../fortran/gaas.amn
          ${CMAKE_CURRENT_SOURCE_DIR}/../fortran/gaas.eig
          ${CMAKE_CURRENT_SOURCE_DIR}/../fortran/gaas.mmn
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

enable_testing()
add_test(NAME run_dlwf_getters
         COMMAND $<TARGET_FILE:dlwf_getters>
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
