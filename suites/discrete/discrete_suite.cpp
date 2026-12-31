// SPDX-License-Identifier: GPL-3.0-or-later
// Discrete suite case-vector assembly and registration.
#include "discrete_suite_helpers.hpp"

namespace discrete_gen {

std::vector<CaseData> build_all_cases() {
    BuildContext ctx;
    ctx.build_section_01();
    ctx.build_section_02();
    ctx.build_section_03();
    ctx.build_section_04();
    ctx.build_section_05();
    ctx.build_section_06();
    ctx.build_section_07();
    ctx.build_section_08();
    ctx.build_section_09();
    ctx.build_section_10();
    ctx.build_section_11();
    ctx.build_section_12();
    ctx.build_section_13();
    ctx.build_section_14();
    ctx.build_section_15();
    ctx.build_section_16();
    ctx.build_section_17();
    ctx.build_section_18();
    ctx.build_section_19();
    ctx.build_section_20();
    ctx.build_section_21();
    ctx.build_section_22();
    ctx.build_section_23();
    ctx.build_section_24();
    ctx.build_section_25();
    ctx.build_section_26();
    ctx.build_section_27();
    ctx.build_section_28();
    ctx.build_section_29();
    ctx.build_section_30();
    ctx.build_section_31();
    ctx.build_section_32();
    ctx.build_section_33();
    ctx.build_section_34();
    ctx.build_section_35();
    if (ctx.cases.size() != 2500)
        throw ValidationError("discrete suite generated " + std::to_string(ctx.cases.size()) +
                              " cases instead of 2500");
    return std::move(ctx.cases);
}

} // namespace discrete_gen

using namespace discrete_gen;

void register_discrete_suite() {
    harness::lazy_loop("discrete", 2500, [](int index) {
        static const std::vector<CaseData> cases = build_all_cases();
        if (index < 0 || static_cast<size_t>(index) >= cases.size())
            throw ValidationError("discrete case index out of range");
        const CaseData& c = cases[static_cast<size_t>(index)];
        dsc::emit_discrete_case(c.capability, c.operation, c.params, c.expected,
                                c.input, c.validation_method);
    });
}
