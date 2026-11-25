include(GoogleTest)

add_executable(TestBiquad
    TestBiquad.cpp
)

target_link_libraries(TestBiquad
    PRIVATE
        DSP::DSPlib
        GTest::gtest_main
)

gtest_discover_tests(TestBiquad)

add_executable(TestFilterDesign
    TestFilterDesign.cpp
)

target_link_libraries(TestFilterDesign
    PRIVATE
        DSP::DSPlib
        GTest::gtest_main
)

gtest_discover_tests(TestFilterDesign)

add_executable(TestFilterChain
    TestFilterChain.cpp
)

target_link_libraries(TestFilterChain
    PRIVATE
        DSP::DSPlib
        GTest::gtest_main
)

gtest_discover_tests(TestFilterChain)

add_executable(TestParametricEQ
    TestParametricEQ.cpp
)

target_link_libraries(TestParametricEQ
    PRIVATE
        DSP::DSPlib
        GTest::gtest_main
)

gtest_discover_tests(TestParametricEQ)
