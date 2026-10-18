cmake_minimum_required(VERSION 3.15)
project(slim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -funroll-loops -march=native -flto -fno-fat-lto-objects -ffast-math")
    set(CMAKE_EXE_LINKER_FLAGS_RELEASE "-flto -O3")
endif()

set(SLIM_SOURCES
    src/adaptive_filter.cpp
    src/backtracking_verifier.cpp
    src/config.cpp
    src/dominance_index.cpp
    src/graph_io.cpp
    src/index.cpp
    src/k_hop_neighborhood.cpp
    src/label_encoder.cpp
    src/labeled_graph.cpp
    src/matcher.cpp
    src/rank_selection.cpp
    src/spectral_operator.cpp)

add_library(slim STATIC ${SLIM_SOURCES})
target_include_directories(slim PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(slim PUBLIC cxx_std_17)

add_executable(slim_index src/slim_index_main.cpp)
target_link_libraries(slim_index PRIVATE slim)

add_executable(slim_query src/slim_query_main.cpp)
target_link_libraries(slim_query PRIVATE slim)
