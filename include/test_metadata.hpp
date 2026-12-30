// SPDX-License-Identifier: GPL-3.0-or-later
// Lightweight metadata lookup for lazy test families.
#pragma once

#include <string>
#include <vector>

namespace harness {

struct TestMetadataEntry {
    const char* domain;
    const char* category;
    const char* difficulty;
    const char* description;
    int category_index;
};

// Returns nullptr when no generated metadata entry exists for the id.
const TestMetadataEntry* lookup_generated_metadata(const std::string& domain, int number);
std::string classify_cost_class(const std::string& domain, const std::string& category,
                                const std::string& difficulty);
std::vector<std::string> classify_tags(const std::string& domain, const std::string& category,
                                       const std::string& difficulty,
                                       const std::string& cost_class);

} // namespace harness
