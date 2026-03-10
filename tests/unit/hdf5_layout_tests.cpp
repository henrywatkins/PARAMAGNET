#include "io/hdf5_writer.h"

#include <catch2/catch_test_macros.hpp>

TEST_CASE("hdf5 schema description advertises canonical groups", "[hdf5]") {
    const auto schema = pmagnet::io::Hdf5RunWriter::default_schema_description();
    REQUIRE(schema.find("/fields") != std::string::npos);
    REQUIRE(schema.find("/mesh") != std::string::npos);
    REQUIRE(schema.find("/time") != std::string::npos);
}
