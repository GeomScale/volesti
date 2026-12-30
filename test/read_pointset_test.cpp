// VolEsti (volume computation and sampling library)

// Licensed under GNU LGPL.3, see LICENCE file

#include "doctest.h"
#include <fstream>
#include <sstream>
#include <vector>

#include "misc/misc.h"

TEST_CASE("read_pointset_parsing") {
    std::istringstream is(
        "cube10.ine\n"
        "H-representation\n"
        "begin\n"
        " 3 3 real\n"
        " 1 1 0\n"
        " 0 1/2 2\n"
        " 3 0 4");
    std::vector<std::vector<double>> Pin;
    read_pointset(is, Pin);

    REQUIRE(Pin.size() == 4);
    CHECK(Pin[0] == std::vector<double>({3.0, 3.0}));
    CHECK(Pin[1] == std::vector<double>({1.0, 1.0, 0.0}));
    REQUIRE(Pin[2].size() == 3);
    CHECK(Pin[2][0] == 0.0);
    CHECK(Pin[2][1] == doctest::Approx(0.5));
    CHECK(Pin[2][2] == 2.0);
    CHECK(Pin[3] == std::vector<double>({3.0, 0.0, 4.0}));
}

TEST_CASE("read_pointset_blank_lines") {
    std::istringstream is("\n   \n1 2\n\n3 4");
    std::vector<std::vector<double>> Pin;
    read_pointset(is, Pin);

    REQUIRE(Pin.size() == 2);
    CHECK(Pin[0] == std::vector<double>({1.0, 2.0}));
    CHECK(Pin[1] == std::vector<double>({3.0, 4.0}));
}

TEST_CASE("read_pointset_failed_stream") {
    std::ifstream missing("data/this_file_does_not_exist.ine");
    REQUIRE(!missing.is_open());
    std::vector<std::vector<double>> Pin;
    read_pointset(missing, Pin);
    CHECK(Pin.empty());

    std::istringstream failed("1 2\n3 4\n");
    failed.setstate(std::ios::failbit);
    read_pointset(failed, Pin);
    CHECK(Pin.empty());
}
