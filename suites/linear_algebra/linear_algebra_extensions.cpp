// SPDX-License-Identifier: GPL-3.0-or-later
// linear_algebra_extensions suite materialization and registration.
#include "linear_algebra_extensions_helpers.hpp"

namespace {

using namespace la_ext_gen;

ext::CaseSpec build_la(const ext::CategoryBlock& block, int j) {
    ext::CaseSpec cs;
    cs.operation = block.operation;
    cs.comparator = "fields";
    cs.abs_tol = 1e-7;
    cs.rel_tol = 1e-7;
    const std::string cat = block.category;
    switch (block.family) {
    case 0:
        build_family_0(cs, cat, j);
        break;
    case 1:
        build_family_1(cs, cat, j);
        break;
    case 2:
        build_family_2(cs, cat, j);
        break;
    case 3:
        build_family_3(cs, cat, j);
        break;
    case 4:
        build_family_4(cs, cat, j);
        break;
    case 5:
        build_family_5(cs, cat, j);
        break;
    case 6:
        build_family_6(cs, cat, j);
        break;
    case 7:
        build_family_7(cs, cat, j);
        break;
    case 8:
        build_family_8(cs, cat, j);
        break;
    case 9:
        build_family_9(cs, cat, j);
        break;
    case 10:
        build_family_10(cs, cat, j);
        break;
    case 11:
        build_family_11(cs, cat, j);
        break;
    case 12:
        build_family_12(cs, cat, j);
        break;
    case 13:
        build_family_13(cs, cat, j);
        break;
    case 14:
        build_family_14(cs, cat, j);
        break;
    case 15:
        build_family_15(cs, cat, j);
        break;
    default:
        throw harness::ValidationError("unknown linear algebra extension family");
    }
    return cs;
}


void materialize_la(int index) {
    int rem = index;
    for (const auto& b : ext::linear_algebra_blocks) {
        if (rem < b.count) {
            ext::emit_case("linear_algebra", b.category, build_la(b, rem));
            return;
        }
        rem -= b.count;
    }
    throw harness::ValidationError("linear algebra extension index out of range");
}

} // namespace

void register_la_extensions() {
    harness::lazy_loop("linear_algebra", ext::linear_algebra_total, [](int index) {
        materialize_la(index);
    });
}
