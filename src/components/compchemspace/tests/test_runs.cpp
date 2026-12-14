#include "utest.h"
#include <compchemspace/compchemspace_core.h>
#include <core/md_arena_allocator.h>
#include <core/md_allocator.h>
#include <cstdlib>
#include <fstream>
#include <iterator>

namespace {
bool validate(const std::string& text) {
    md_allocator_i* arena = md_arena_allocator_create(md_get_heap_allocator(), 4096);
    md_json_t* document = md_json_parse({text.data(), text.size()}, arena, nullptr);
    std::string error;
    const bool result = document && compchemspace_validate_runs(md_json_root(document), error);
    md_arena_allocator_destroy(arena);
    return result;
}
const char* case_json = R"({"id":"one","execution_status":"interrupted","family":"QM","task":"SCF",
    "software":"VeloxChem","system":"water","ref":"one","atoms":3,"steps":null,
    "system_time_s":null,"execution_time_s":null,"energy_kwh":null})";
}

UTEST(viamd_compchemspace, unknown_and_interrupted_cases_are_not_dropped) {
    EXPECT_TRUE(validate(std::string(R"({"references":[],"cases":[)") + case_json + "]}"));
    EXPECT_TRUE(validate(R"({"references":[],"cases":[]})"));
}

UTEST(viamd_compchemspace, malformed_refresh_is_rejected) {
    EXPECT_FALSE(validate(R"({"references":[]})"));
    EXPECT_FALSE(validate(R"({"references":[],"cases":{}})"));
    EXPECT_FALSE(validate(R"({"references":[],"cases":[null]})"));
    std::string invalid = case_json;
    invalid.replace(invalid.find("\"atoms\":3"), 9, "\"atoms\":3.5");
    EXPECT_FALSE(validate(std::string(R"({"references":[],"cases":[)") + invalid + "]}"));
    invalid = case_json;
    invalid.replace(invalid.find("\"execution_time_s\":null"), 23, "\"execution_time_s\":Infinity");
    EXPECT_FALSE(validate(std::string(R"({"references":[],"cases":[)") + invalid + "]}"));
}

UTEST(viamd_compchemspace, duplicate_attempts_are_rejected) {
    EXPECT_FALSE(validate(std::string(R"({"references":[],"cases":[)") + case_json + "," + case_json + "]}"));
}

UTEST(viamd_compchemspace, external_workspace_projection) {
    const char* path = std::getenv("KCSC_TEST_IMPACT_RUNS");
    if (!path) UTEST_SKIP("Set KCSC_TEST_IMPACT_RUNS to validate a generated workspace runs.json");
    std::ifstream stream(path);
    ASSERT_TRUE(stream.good());
    const std::string text((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    EXPECT_TRUE(validate(text));
}
