set(CMAKE_MFC_FLAG 2)
add_executable(hartreefock_hydrogen EXCLUDE_FROM_ALL compare.cpp FluorideRotor.h)
target_link_libraries(hartreefock_hydrogen PRIVATE HartreeFock::Numerics)
