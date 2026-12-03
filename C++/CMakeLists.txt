cmake_minimum_required(VERSION 3.16)

project(FlightDynamics LANGUAGES CXX)

find_package(Eigen3 3.4 REQUIRED CONFIG)

add_library(flight_dynamics STATIC
    src/aero_template.cpp
    src/atmo_template.cpp
    src/dynamics_6DOF_ECEF.cpp
    src/gravity_J4_ECEF.cpp
    src/prop_template.cpp
    src/wind_template.cpp
)
target_compile_features(flight_dynamics PUBLIC cxx_std_17)
target_include_directories(flight_dynamics PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(flight_dynamics PUBLIC Eigen3::Eigen)

add_executable(compute_dynamics compute_dynamics.cpp)
target_link_libraries(compute_dynamics PRIVATE flight_dynamics)

add_executable(solve_ode solve_ode.cpp)
target_link_libraries(solve_ode PRIVATE flight_dynamics)
