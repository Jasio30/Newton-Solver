cmake_minimum_required(VERSION 3.20)
project(ProjectEAN VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_GUI "Build Qt6 desktop GUI" ON)
option(BUILD_TESTS "Build automated test suite" ON)

# Locate MPFR and GMP
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
    pkg_check_modules(MPFR QUIET IMPORTED_TARGET mpfr)
    pkg_check_modules(GMP QUIET IMPORTED_TARGET gmp)
endif()

add_library(newton_mpfr INTERFACE)

if(TARGET PkgConfig::MPFR)
    target_link_libraries(newton_mpfr INTERFACE PkgConfig::MPFR)
else()
    find_path(MPFR_INCLUDE_DIR NAMES mpfr.h REQUIRED)
    find_library(MPFR_LIBRARY NAMES mpfr REQUIRED)
    target_include_directories(newton_mpfr SYSTEM INTERFACE "${MPFR_INCLUDE_DIR}")
    target_link_libraries(newton_mpfr INTERFACE "${MPFR_LIBRARY}")
endif()

if(TARGET PkgConfig::GMP)
    target_link_libraries(newton_mpfr INTERFACE PkgConfig::GMP)
else()
    find_library(GMP_LIBRARY NAMES gmp REQUIRED)
    target_link_libraries(newton_mpfr INTERFACE "${GMP_LIBRARY}")
endif()

set(NEWTON_WARNING_FLAGS
    -Wall
    -Wextra
    -Wpedantic
    -Wconversion
    -Wshadow
)

# Core library
add_library(newton_core STATIC
    src/interval.cpp
    src/expression.cpp
    src/solver.cpp
    src/presets.cpp
    src/formatting.cpp
)

target_include_directories(newton_core
    PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

target_link_libraries(newton_core
    PUBLIC
        newton_mpfr
)

target_compile_options(newton_core
    PRIVATE
        ${NEWTON_WARNING_FLAGS}
)

# CLI executable
add_executable(newton_cli
    src/cli_main.cpp
)

target_link_libraries(newton_cli
    PRIVATE
        newton_core
)

target_compile_options(newton_cli
    PRIVATE
        ${NEWTON_WARNING_FLAGS}
)

# Optional Qt6 desktop GUI
set(NEWTON_HAS_QT_WIDGETS OFF)
if(BUILD_GUI)
    find_package(Qt6 COMPONENTS Widgets QUIET)
    if(Qt6_FOUND)
        set(NEWTON_HAS_QT_WIDGETS ON)

        add_library(newton_gui_lib STATIC
            src/gui/plot_widget.cpp
            src/gui/main_window.cpp
        )

        set_target_properties(newton_gui_lib PROPERTIES
            AUTOMOC ON
        )

        target_include_directories(newton_gui_lib
            PUBLIC
                "${CMAKE_CURRENT_SOURCE_DIR}/src/gui"
        )

        target_link_libraries(newton_gui_lib
            PUBLIC
                newton_core
                Qt6::Widgets
        )

        target_compile_options(newton_gui_lib
            PRIVATE
                ${NEWTON_WARNING_FLAGS}
        )

        add_executable(newton_gui
            src/gui/gui_main.cpp
        )

        set_target_properties(newton_gui PROPERTIES
            AUTOMOC ON
        )

        target_link_libraries(newton_gui
            PRIVATE
                newton_gui_lib
        )

        target_compile_options(newton_gui
            PRIVATE
                ${NEWTON_WARNING_FLAGS}
        )
    else()
        message(STATUS "Qt6 Widgets not found; skipping newton_gui target.")
    endif()
endif()

# Automated test suite
if(BUILD_TESTS)
    enable_testing()

    add_executable(test_interval tests/test_interval.cpp)
    target_link_libraries(test_interval PRIVATE newton_core)
    target_include_directories(test_interval PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests")
    target_compile_options(test_interval PRIVATE ${NEWTON_WARNING_FLAGS})
    add_test(NAME test_interval COMMAND test_interval)

    add_executable(test_expression tests/test_expression.cpp)
    target_link_libraries(test_expression PRIVATE newton_core)
    target_include_directories(test_expression PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests")
    target_compile_options(test_expression PRIVATE ${NEWTON_WARNING_FLAGS})
    add_test(NAME test_expression COMMAND test_expression)

    add_executable(test_solver tests/test_solver.cpp)
    target_link_libraries(test_solver PRIVATE newton_core)
    target_include_directories(test_solver PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests")
    target_compile_options(test_solver PRIVATE ${NEWTON_WARNING_FLAGS})
    add_test(NAME test_solver COMMAND test_solver)

    # CLI integration smoke tests
    add_test(
        NAME cli_list_presets
        COMMAND $<TARGET_FILE:newton_cli> --list-presets
    )
    add_test(
        NAME cli_preset_interval
        COMMAND $<TARGET_FILE:newton_cli> --preset 0 --mode interval --history
    )
    add_test(
        NAME cli_custom_json
        COMMAND $<TARGET_FILE:newton_cli> -e "cos(x) = x" --a 0 --b 1 --format json
    )
    add_test(
        NAME cli_no_root_fails
        COMMAND $<TARGET_FILE:newton_cli> -e "x^2 - 2" --mode interval --a 2 --b 3
    )
    set_tests_properties(cli_no_root_fails PROPERTIES WILL_FAIL TRUE)

    if(NEWTON_HAS_QT_WIDGETS)
        find_package(Qt6 COMPONENTS Test QUIET)
        if(Qt6_FOUND)
            add_executable(test_gui tests/test_gui.cpp)
            set_target_properties(test_gui PROPERTIES AUTOMOC ON)
            target_link_libraries(test_gui
                PRIVATE
                    newton_gui_lib
                    Qt6::Test
            )
            target_compile_options(test_gui PRIVATE ${NEWTON_WARNING_FLAGS})
            add_test(NAME test_gui COMMAND test_gui)
            set_tests_properties(test_gui PROPERTIES
                ENVIRONMENT "QT_QPA_PLATFORM=offscreen"
            )
        else()
            message(STATUS "Qt6 Test not found; skipping test_gui target.")
        endif()
    endif()
endif()
