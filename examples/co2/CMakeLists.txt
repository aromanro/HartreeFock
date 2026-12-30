set(CMAKE_MFC_FLAG 2)
add_executable(hartreefock_co2 EXCLUDE_FROM_ALL main.cpp)
target_link_libraries(hartreefock_co2 PRIVATE HartreeFock::Numerics)

add_executable(hartreefock_co2_n2 EXCLUDE_FROM_ALL n2.cpp)
target_link_libraries(hartreefock_co2_n2 PRIVATE HartreeFock::Numerics)

add_executable(hartreefock_co2_response EXCLUDE_FROM_ALL GeneralResponse.cpp)
target_link_libraries(hartreefock_co2_response PRIVATE HartreeFock::Numerics)

add_executable(hartreefock_co2_baseline EXCLUDE_FROM_ALL cartesian/compare.cpp)
target_link_libraries(hartreefock_co2_baseline PRIVATE HartreeFock::Numerics)
