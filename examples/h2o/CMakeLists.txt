set(CMAKE_MFC_FLAG 2)
add_executable(hartreefock_h2o EXCLUDE_FROM_ALL main.cpp)
target_link_libraries(hartreefock_h2o PRIVATE HartreeFock::Numerics)
