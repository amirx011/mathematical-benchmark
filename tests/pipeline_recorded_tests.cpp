// SPDX-License-Identifier: GPL-3.0-or-later
// Recorded-response decision pipeline grading tests.
#include "pipeline_test_common.hpp"

void test_recorded_pipeline() {
    const capability_manifest::Manifest manifest = capability_manifest::Manifest::from_file(
        capability_manifest::find_repo_path("tests/fixtures/sample_manifest.json"));

    // --- Decision pipeline with recorded responses ---
    {
        // Correct supported answer -> pass.
        auto tc = make_case();
        auto c = linear_contract();
        auto r = grade_recorded(manifest, tc, c, calc_response("2"));
        expect("recorded correct -> PASS", r.status == harness::Status::PASS);
        expect("recorded correct failure kind empty", r.engine_failure_kind.empty());

        // Wrong answer on supported capability -> wrong engine answer.
        r = grade_recorded(manifest, tc, c, calc_response("3"));
        expect("recorded wrong -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("recorded wrong failure kind", r.engine_failure_kind == "answer_mismatch");
        expect("wrong has expected/answer metadata",
               r.engine_expected == "2" && !r.engine_answer.empty());

        // Numeric comparator wrong answer -> wrong_numeric_value.
        auto cn = linear_contract("2", "real_tol");
        cn.oracle.abs_tol = 1e-9;
        cn.oracle.rel_tol = 1e-8;
        r = grade_recorded(manifest, tc, cn, calc_response("4"));
        expect("recorded numeric wrong kind", r.engine_failure_kind == "wrong_numeric_value");

        // Reviewed-absent manifest capability is re-probed against the live
        // core on every run; only a real absent/rejected/invalid response
        // remains not supported.
        auto tc_unsup = make_case("ComplexGeometry.RootsOfUnity");
        auto cu = harness::make_problem_contract(
            "ComplexGeometry.RootsOfUnity",
            harness::calc_problem("(1+2*i)*(3-4*i)"),
            "6", "exact");
        r = grade_recorded(manifest, tc_unsup, cu,
                           calc_response("6", true, false, "capability_not_exposed"));
        expect("unsupported live rejection -> NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);
        expect("unsupported live rejection no failure kind", r.engine_failure_kind.empty());

        // Engine fixed/changed: structurally valid correct answer promotes the
        // capability for this run and is compared against the oracle.
        r = grade_recorded(manifest, tc_unsup, cu, calc_response("6"));
        expect("live fixed capability promoted to PASS", r.status == harness::Status::PASS);
        expect("promoted pass capability state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // Structurally valid but wrong live answer also shows the capability
        // is now exposed; it must be wrong engine answer, not not supported.
        r = grade_recorded(manifest, tc_unsup, cu, calc_response("7"));
        expect("live promoted wrong answer -> WRONG",
               r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("promoted wrong answer kind", r.engine_failure_kind == "answer_mismatch");
        expect("promoted wrong answer state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // Topic-backend manifest-unsupported capability follows the same
        // live-promotion rule.
        auto tc_topic_unsup = make_case("ComplexGeometry.RootsOfUnity");
        auto ctu = harness::make_problem_contract(
            "ComplexGeometry.RootsOfUnity",
            harness::topic_problem("ode.dde",
                                   {{"rhs", "-0.3*y(t - tau)"}, {"history", "1"},
                                    {"tau", 0.3}, {"t0", 0}, {"tend", 0.4},
                                    {"steps_per_tau", 60}}),
            "1", "exact");
        std::string topic_valid =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"1\"},\"functions\":[\"1\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_topic_unsup, ctu, topic_valid);
        expect("topic live fixed capability promoted to PASS", r.status == harness::Status::PASS);
        expect("topic promoted state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // B5.3: an implicit energy first integral (even when verified=true)
        // must not promote a reviewed-NotExposed capability; an explicit y(x)
        // closed form still promotes normally.
        auto tc_b53 = make_case("B5.3_nonlinear_second_order");
        auto cb53 = harness::make_problem_contract(
            "B5.3_nonlinear_second_order", harness::ode_problem("y'' = y^3"),
            "1", "exact", 1e-5, 1e-5, false, false, true);
        std::string implicit_energy =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"-10/3*y^3 - C + 1/2*y'^2\"},"
            "\"functions\":[\"y = -10/3*y^3 - C + 1/2*y'^2\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_b53, cb53, implicit_energy);
        expect("B5.3 implicit energy stays NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);
        std::string explicit_closed =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"1\"},\"functions\":[\"y = 1\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_b53, cb53, explicit_closed);
        expect("B5.3 explicit y(x) promotes",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);
        expect("B5.3 explicit y(x) not NOT_SUPPORTED",
               r.status != harness::Status::NOT_SUPPORTED);

        // Contract-level unsupported override.
        auto cov = harness::unsupported_contract(linear_contract(), "not exposed in test");
        r = grade_recorded(manifest, tc, cov, calc_response("2"));
        expect("contract unsupported override -> NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);

        // Malformed supported response -> wrong engine answer malformed_response.
        r = grade_recorded(manifest, tc, c, "{not json");
        expect("malformed JSON -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("malformed JSON kind", r.engine_failure_kind == "malformed_response");
        r = grade_recorded(manifest, tc, c, "null");
        expect("null JSON -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);

        // Null pointer / transport runtime error -> engine_runtime_error.
        r = grade_recorded(manifest, tc, c, "", "engine returned null pointer");
        expect("runtime error -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("runtime error kind", r.engine_failure_kind == "engine_runtime_error");

        // Supported response failing structural check.
        r = grade_recorded(manifest, tc, c, calc_response("2", false));
        expect("closed_form missing -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("closed_form missing kind", r.engine_failure_kind == "incomplete_answer");
        r = grade_recorded(manifest, tc, c,
                           calc_response("2", true, false, "calc.bad_expression"));
        expect("rejected request -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("rejected request kind",
               r.engine_failure_kind == "request_rejected_on_supported_capability");

        // Topic route named_values comparison.
        auto tct = make_case("D2.1_square_linear_system");
        auto ct = harness::make_problem_contract(
            "D2.1_square_linear_system",
            harness::topic_problem("linalg.solve"),
            "{\"x\":[1.0,2.0]}", "named_values", 1e-8, 1e-8,
            true, false, true);
        std::string topic_ok =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"x = (1, 2)\"},"
            "\"functions\":[\"x_1 = 1\",\"x_2 = 2\"],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_ok);
        expect("topic correct -> PASS", r.status == harness::Status::PASS);
        std::string topic_bad =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"x = (1, 3)\"},"
            "\"functions\":[\"x_1 = 1\",\"x_2 = 3\"],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_bad);
        expect("topic wrong -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        std::string topic_unverified =
            "{\"ok\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"y'(x) = 0\"},\"functions\":[],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_unverified);
        expect("topic unverified -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("topic unverified kind", r.engine_failure_kind == "incomplete_answer");

        // --- New phase-0 domain comparators recorded-response grading ---
        struct DomainComparatorCase {
            const char* name;
            const char* operation;
            const char* comparator;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
            const char* good_solution;
            const char* bad_solution;
        };
        const DomainComparatorCase domain_cases[] = {
            {"distribution_summary", "stat.hypothesis_test", "distribution_summary",
             R"({"statistic":1.96,"p_value":0.05,"decision":"reject"})",
             R"({"statistic":1.96,"p_value":0.05,"decision":"reject"})",
             R"({"statistic":1.96,"p_value":0.20,"decision":"reject"})", "ok", "ok"},
            {"vector_calculus", "mvc.divergence", "vector_calculus",
             R"({"divergence":3.0})",
             R"({"divergence":3.0})",
             R"({"divergence":4.0})", "ok", "ok"},
            {"eigen_spectrum", "linalg.symmetric_eigen", "eigen_spectrum",
             R"({"eigenvalues":[[2,1],[2,-1],[3,0]]})",
             R"({})",
             R"({})", "3, 2+i, 2-i", "3, 2+i, 4-i"},
            {"special_function", "special.bessel", "special_function",
             R"({"value":0.7651976866})",
             R"({"value":0.7651976866})",
             R"({"value":0.5})", "ok", "ok"},
            {"contour_series", "complex.residue", "contour_series",
             R"({"residue":0.5})",
             R"({"residue":0.5})",
             R"({"residue":1.5})", "ok", "ok"},
            {"tensor_tol", "stat.moments", "tensor_tol",
             "[[[1,2],[3,4]],[[5,6],[7,8]]]",
             "{}", "{}", "[[[1,2],[3,4]],[[5,6],[7,8]]]",
             "[[[1,2],[3,4]],[[5,6],[7,9]]]"}
        };
        for (const auto& dc : domain_cases) {
            auto dcc = harness::make_problem_contract(
                "A1.1_linear_equations",
                harness::topic_problem(dc.operation, {{"kind", dc.name}}),
                dc.expected_json, dc.comparator, 1e-6, 1e-6);
            auto dctc = make_case();
            auto ok = grade_recorded(manifest, dctc, dcc,
                                     structured_response(dc.good_fields, dc.good_solution));
            expect(std::string(dc.name) + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, dctc, dcc,
                                        structured_response(dc.bad_fields, dc.bad_solution));
            expect(std::string(dc.name) + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            auto malformed = grade_recorded(manifest, dctc, dcc, "{not json");
            expect(std::string(dc.name) + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(dc.operation, {{"kind", dc.name}}),
                dc.expected_json, dc.comparator, 1e-6, 1e-6);
            auto unsupported = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                structured_response(dc.good_fields, dc.good_solution));
            // A structurally valid live response promotes a reviewed-absent
            // capability, so check the explicit not-exposed response path too.
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string(dc.name) + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
            (void)unsupported;
        }

        // --- Phase 1.3 discrete contract shapes recorded-response grading ---
        struct DiscreteResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const DiscreteResponseCase discrete_cases[] = {
            {"Discrete.Combinations", "discrete.combinations",
             R"({"task":"binomial","n":10,"k":3})",
             R"({"binomial":120})",
             R"({"binomial":120})",
             R"({"binomial":119})"},
            {"Discrete.GraphShortestPath", "discrete.graph_paths",
             R"({"task":"shortest","n":3,"edges":[],"source":0,"sink":2})",
             R"({"reachable":false,"distance":null,"path":[]})",
             R"({"reachable":false,"distance":null,"path":[]})",
             R"({"reachable":true,"distance":0,"path":[0,2]})"},
            {"Discrete.RelationProperties", "discrete.relation",
             R"({"matrix":[[1,1],[1,1]]})",
             R"({"reflexive":true,"symmetric":true,"transitive":true,"antisymmetric":false,"equivalence":true,"partial_order":false,"total_order":false,"classification":"equivalence relation","closure":[[1,1],[1,1]]})",
             R"({"reflexive":true,"symmetric":true,"transitive":true,"antisymmetric":false,"equivalence":true,"partial_order":false,"total_order":false,"classification":"equivalence relation","closure":[[1,1],[1,1]]})",
             R"({"reflexive":false,"symmetric":true,"transitive":true,"antisymmetric":false,"equivalence":false,"partial_order":false,"total_order":false,"classification":"none","closure":[[1,1],[1,1]]})"}
        };
        for (const auto& dc : discrete_cases) {
            nlohmann::json params = nlohmann::json::parse(dc.params_json);
            auto dcc = harness::make_problem_contract(
                dc.capability,
                harness::topic_problem(dc.operation, params),
                dc.expected_json, "fields", 0.0, 0.0);
            auto dctc = make_case(dc.capability);
            auto ok = grade_recorded(manifest, dctc, dcc,
                                     structured_response(dc.good_fields));
            expect(std::string("discrete ") + dc.operation + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, dctc, dcc,
                                        structured_response(dc.bad_fields));
            expect(std::string("discrete ") + dc.operation + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("discrete ") + dc.operation + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());
            auto malformed = grade_recorded(manifest, dctc, dcc, "{not json");
            expect(std::string("discrete ") + dc.operation + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(dc.operation, params),
                dc.expected_json, "fields", 0.0, 0.0);
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string("discrete ") + dc.operation + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
        }

        // --- Phase 1.4 complex-analysis contract shapes recorded-response grading ---
        struct ComplexResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const ComplexResponseCase complex_cases[] = {
            {"ComplexAnalysis.Arithmetic", "complex.arithmetic",
             R"j({"case":"evaluate","expression":"(2 + 3*i)*(1 - i)"})j",
             R"({"value":[5,1]})",
             R"({"value":[5.0000001,1.0000001]})",
             R"({"value":[5,2]})"},
            {"ComplexAnalysis.ModulusArgument", "complex.arithmetic",
             R"j({"case":"modulus","expression":"(3 + 4*i)"})j",
             R"({"modulus":5})",
             R"({"modulus":5})",
             R"({"modulus":5.5})"},
            {"ComplexAnalysis.PolynomialRoots", "complex.roots",
             R"({"case":"polynomial_roots","coefficients":[[1,0],[0,0],[1,0]]})",
             R"({"root_set":{"__multiset__":[[0,1],[0,-1]]}})",
             R"({"root_set":[[0,-1],[0,1]]})",
             R"({"root_set":[[0,1],[0,2]]})"},
            {"ComplexAnalysis.MobiusTransformations", "complex.mobius",
             R"({"case":"mobius","a":[0,0],"b":[1,0],"c":[1,0],"d":[0,0],"z1":[1,0],"z2":[2,0],"z3":[3,0],"z4":[4,0]})",
             R"({"determinant":[-1,0],"images":[[1,0],[0.5,0],[0.3333333333,0],[0.25,0]],"cross_ratio_before":[1,0],"cross_ratio_after":[1,0],"fixed_points":{"__multiset__":[[1,0],[-1,0]]}})",
             R"({"determinant":[-1,0],"images":[[1,0],[0.5,0],[0.3333333333,0],[0.25,0]],"cross_ratio_before":[1,0],"cross_ratio_after":[1,0],"fixed_points":[[-1,0],[1,0]]})",
             R"({"determinant":[-1,0],"images":[[1,0],[0.5,0],[0.3333333333,0],[0.25,0]],"cross_ratio_before":[1,0],"cross_ratio_after":[1,0],"fixed_points":[[-1,0],[2,0]]})"}
        };
        for (const auto& cc : complex_cases) {
            nlohmann::json params = nlohmann::json::parse(cc.params_json);
            auto ccc = harness::make_problem_contract(
                cc.capability,
                harness::topic_problem(cc.operation, params),
                cc.expected_json, "fields", 1e-6, 1e-6);
            auto cctc = make_case(cc.capability);
            auto ok = grade_recorded(manifest, cctc, ccc,
                                     structured_response(cc.good_fields));
            expect(std::string("complex ") + cc.operation + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, cctc, ccc,
                                        structured_response(cc.bad_fields));
            expect(std::string("complex ") + cc.operation + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("complex ") + cc.operation + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());
            auto malformed = grade_recorded(manifest, cctc, ccc, "{not json");
            expect(std::string("complex ") + cc.operation + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(cc.operation, params),
                cc.expected_json, "fields", 1e-6, 1e-6);
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string("complex ") + cc.operation + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
        }

        // --- Phase 1.5 PDE contract shapes recorded-response grading ---
        struct PdeResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const PdeResponseCase pde_cases[] = {
            {"PDE.Classify", "pde.classify",
             R"j({"case":"constant","A":1,"B":0,"C":-4})j",
             R"({"classification":"hyperbolic","discriminant":16})",
             R"({"classification":"hyperbolic","discriminant":16.0000001})",
             R"({"classification":"elliptic","discriminant":16})"},
            {"PDE.FourierSeries", "pde.fourier_series",
             R"j({"f":"x","L":1,"n":2,"x":0.5})j",
             R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366197724,-0.3183098862],"value":0.6366197724})",
             R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366198,-0.3183099],"value":0.6366198})",
             R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366198,0.3183099],"value":0.6366198})"}
        };
        for (const auto& pc : pde_cases) {
            nlohmann::json params = nlohmann::json::parse(pc.params_json);
            auto pcc = harness::make_problem_contract(
                pc.capability,
                harness::topic_problem(pc.operation, params),
                pc.expected_json, "fields", 1e-5, 1e-5);
            auto pctc = make_case(pc.capability);
            auto ok = grade_recorded(manifest, pctc, pcc,
                                     structured_response(pc.good_fields));
            expect(std::string("pde ") + pc.operation + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, pctc, pcc,
                                        structured_response(pc.bad_fields));
            expect(std::string("pde ") + pc.operation + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("pde ") + pc.operation + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());
            auto malformed = grade_recorded(manifest, pctc, pcc, "{not json");
            expect(std::string("pde ") + pc.operation + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(pc.operation, params),
                pc.expected_json, "fields", 1e-5, 1e-5);
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string("pde ") + pc.operation + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
        }

        // --- Phase 1.6 numerical contract shapes recorded-response grading ---
        struct NumericalResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const NumericalResponseCase numerical_cases[] = {
            {"NUM.RootFinding.Bisection", "num.root_finding",
             R"j({"method":"bisection","f":"x^2 - 2","a":1,"b":2,"tol":1e-10,"max_iter":200})j",
             R"({"root":1.4142135624,"residual":0})",
             R"({"root":1.4142136,"residual":0.0000001})",
             R"({"root":1.5,"residual":0})"},
            {"NUM.RootFinding.MultiRoot", "num.root_finding",
             R"j({"method":"multiroot","f":"(x-1)*(x-2)*(x-3)","a":0,"b":4,"tol":1e-10})j",
             R"({"root_set":{"__set__":[1,2,3]}})",
             R"({"root_set":{"__set__":[3,1,2]}})",
             R"({"root_set":{"__set__":[1,2,4]}})"},
            {"NUM.Interpolation.Lagrange", "num.interpolation",
             R"j({"method":"lagrange","f":"x^2","nodes":[0,1,2],"x":3})j",
             R"({"coefficients":[0,0,1],"value":9})",
             R"({"coefficients":[0.0000001,0.0000001,1],"value":9.0000001})",
             R"({"coefficients":[1,0,0],"value":9})"},
            {"NUM.Interpolation.DividedDifferences", "num.interpolation",
             R"j({"method":"divided_differences","nodes":[0,1,2],"values":[0,1,4],"x":3})j",
             R"({"coefficients":[0,1,1],"value":9})",
             R"({"coefficients":[0,1,1],"value":9})",
             R"({"coefficients":[0,1,2],"value":9})"},
            {"NUM.Interpolation.Chebyshev", "num.interpolation",
             R"j({"method":"chebyshev","f":"x","degree":3,"x":0.5})j",
             R"({"value":0.5,"error":0})",
             R"({"value":0.5000001,"error":0.0000001})",
             R"({"value":0.6,"error":0.1})"},
            {"NUM.Interpolation.Spline", "num.interpolation",
             R"j({"method":"spline","nodes":[0,1,2,3],"values":[0,1,2,3],"x":0.5})j",
             R"({"value":0.5,"derivative":1})",
             R"({"value":0.5,"derivative":1.0})",
             R"({"value":0.5,"derivative":2})"},
            {"NUM.Differentiation.Central", "num.differentiation",
             R"j({"method":"central","f":"x^2","df":"2*x","x":1.5,"h":1e-5})j",
             R"({"derivative":3,"error":0})",
             R"({"derivative":3.0000001,"error":0})",
             R"({"derivative":4,"error":0})"},
            {"NUM.Quadrature.GaussLegendre", "num.quadrature",
             R"j({"method":"gauss_legendre","f":"x^2","points":3,"degree":2,"a":0,"b":1})j",
             R"({"integral":0.3333333333,"error":0})",
             R"({"integral":0.3333334,"error":0})",
             R"({"integral":0.5,"error":0})"},
            {"NUM.Optimization.LinearProgramming", "num.optimization",
             R"j({"method":"linear_programming","f":"3*x + 4*y","c":[3,4],"matrix":[[3,4],[1,0],[0,1]],"rhs":[45,8,6]})j",
             R"({"objective":45})",
             R"({"objective":45.0000001})",
             R"({"objective":44})"},
            {"NUM.Optimization.KktQp", "num.optimization",
             R"j({"method":"kkt_qp","f":"0.5*x^T*Q*x + c^T*x","matrix":[[2,0],[0,2]],"c":[0,0],"constraints":[[1,0]],"rhs":[1]})j",
             R"({"primal":[1,0],"multipliers":[-2],"objective":1})",
             R"({"primal":[1.0000001,0],"multipliers":[-2],"objective":1.0000001})",
             R"({"primal":[1,0],"multipliers":[-2],"objective":2})"},
            {"NUM.Optimization.Convex2D", "num.optimization",
             R"j({"method":"convex_quadratic","task":"convex_2d","f":"x^2 + y^2 - 2*x - 4*y","A":1,"B":0,"C":1,"D":-2,"E":-4,"F":0})j",
             R"({"primal":[1,2],"objective":-5})",
             R"({"primal":[1.0000001,2],"objective":-5})",
             R"({"primal":[0,0],"objective":0})"},
            {"NUM.Conditioning.FloatingPoint", "num.conditioning",
             R"j({"method":"condition_number","f":"log(x + 1)","coef":1,"x":1})j",
             R"({"condition_number":0.7213475204})",
             R"({"condition_number":0.7213476})",
             R"({"condition_number":0.5})"},
            {"NUM.Conditioning.Cancellation", "num.conditioning",
             R"j({"method":"cancellation","f":"sqrt(4 + x) - 2","coef":2,"perturbation_exponent":4,"x":0.0001})j",
             R"({"value":0.00002499984375})",
             R"({"value":0.000025})",
             R"({"value":0.0001})"},
            {"NUM.Conditioning.BackwardError", "num.conditioning",
             R"j({"method":"backward_error","f":"tridiagonal matrix","matrix_family":"tridiagonal","n":2,"diagonal":5,"off_diagonal":-1,"rhs":[1,1]})j",
             R"({"residual":0,"backward_error":0})",
             R"({"residual":0.0000001,"backward_error":0.0000001})",
             R"({"residual":0.1,"backward_error":0.1})"},
            {"NUM.LinearAlgebra.Solve", "num.linear_algebra",
             R"j({"method":"solve","matrix":[[2,1],[1,3]],"rhs":[1,2],"n":2})j",
             R"({"solution":[0.2,0.6],"residual":0})",
             R"({"solution":[0.2000001,0.6000001],"residual":0.0000001})",
             R"({"solution":[0.2,0.7],"residual":0})"},
            {"NUM.LinearAlgebra.Inverse", "num.linear_algebra",
             R"j({"method":"inverse","matrix":[[4,1],[2,3]],"n":2})j",
             R"({"inverse_matrix":[[0.3,-0.1],[-0.2,0.4]],"residual":0})",
             R"({"inverse_matrix":[[0.3000001,-0.1],[-0.2,0.4]],"residual":0})",
             R"({"inverse_matrix":[[0.3,-0.1],[-0.2,0.5]],"residual":0})"},
            {"NUM.LinearAlgebra.LU", "num.linear_algebra",
             R"j({"method":"lu","matrix":[[4,1],[2,3]],"n":2})j",
             R"({"P":[[1,0],[0,1]],"L":[[1,0],[0.5,1]],"U":[[4,1],[0,2.5]]})",
             R"({"P":[[1,0],[0,1]],"L":[[1,0],[0.5000001,1]],"U":[[4,1],[0,2.5]]})",
             R"({"P":[[1,0],[0,1]],"L":[[1,0],[0.4,1]],"U":[[4,1],[0,2.5]]})"},
            {"NUM.LinearAlgebra.QR", "num.linear_algebra",
             R"j({"method":"qr","matrix":[[3,0],[4,0],[0,2]],"n":2})j",
             R"({"Q":[[0.6,0],[0.8,0],[0,1]],"R":[[5,0],[0,2]]})",
             R"({"Q":[[0.6,0],[0.8,0],[0,1]],"R":[[5.0000001,0],[0,2]]})",
             R"({"Q":[[0.6,0],[0.8,0],[0,1]],"R":[[5,0],[0,1]]})"},
            {"NUM.LinearAlgebra.Cholesky", "num.linear_algebra",
             R"j({"method":"cholesky","matrix":[[4,2],[2,5]],"n":2})j",
             R"({"L":[[2,0],[1,2]]})",
             R"({"L":[[2.0000001,0],[1,2]]})",
             R"({"L":[[2,0],[1,1]]})"},
            {"NUM.LinearAlgebra.Eigen", "num.linear_algebra",
             R"j({"method":"eigen","matrix":[[3,0],[0,2]],"n":2,"task":"symmetric_2x2"})j",
             R"({"eigenvalues":[2,3],"eigenvectors":[[0,1],[1,0]]})",
             R"({"eigenvalues":[2.0000001,3],"eigenvectors":[[0,1],[1,0]]})",
             R"({"eigenvalues":[2,4],"eigenvectors":[[0,1],[1,0]]})"},
            {"NUM.LinearAlgebra.SVD", "num.linear_algebra",
             R"j({"method":"svd","matrix":[[3,0],[0,4]],"n":2,"task":"2x2"})j",
             R"({"singular_values":[4,3],"condition_number":1.3333333333})",
             R"({"singular_values":[4.0000001,3],"condition_number":1.3333334})",
             R"({"singular_values":[4,2],"condition_number":2})"},
            {"NUM.LinearAlgebra.LeastSquares", "num.linear_algebra",
             R"j({"method":"least_squares","matrix":[[1,0],[1,1],[1,2]],"rhs":[1,2,3],"n":2,"task":"linear_fit"})j",
             R"({"solution":[1,1],"residual":0})",
             R"({"solution":[1.0000001,1],"residual":0.0000001})",
             R"({"solution":[1,2],"residual":0})"}
        };
        for (const auto& nc : numerical_cases) {
            nlohmann::json params = nlohmann::json::parse(nc.params_json);
            auto ncc = harness::make_problem_contract(
                nc.capability,
                harness::topic_problem(nc.operation, params),
                nc.expected_json, "fields", 1e-6, 1e-6);
            auto nctc = make_case(nc.capability);
            auto ok = grade_recorded(manifest, nctc, ncc,
                                     structured_response(nc.good_fields));
            expect(std::string("numerical ") + nc.capability + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, nctc, ncc,
                                        structured_response(nc.bad_fields));
            expect(std::string("numerical ") + nc.capability + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("numerical ") + nc.capability + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());
            auto malformed = grade_recorded(manifest, nctc, ncc, "{not json");
            expect(std::string("numerical ") + nc.capability + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(nc.operation, params),
                nc.expected_json, "fields", 1e-6, 1e-6);
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string("numerical ") + nc.capability + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
        }

        // --- Phase 1.7 adversarial contract shapes recorded-response grading ---
        struct AdversarialResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const AdversarialResponseCase adversarial_cases[] = {
            {"ADV.SpecialFunctions.Legendre", "adv.special_function_gap",
             R"j({"kind":"legendre","n":1,"x":0.5})j",
             R"({"value":0.5})",
             R"({"value":0.5000001})",
             R"({"value":0.6})"},
            {"ADV.SpecialFunctions.Bessel", "adv.special_function_gap",
             R"j({"kind":"bessel","nu":0,"x":1})j",
             R"({"bessel_j":0.7651976866,"bessel_y":0.0882569642})",
             R"({"bessel_j":0.7651977,"bessel_y":0.088257})",
             R"({"bessel_j":0.8,"bessel_y":0.0882569642})"},
            {"ADV.SpecialFunctions.BesselSeries", "adv.special_function_gap",
             R"j({"kind":"bessel_series","f":"1","nu":0,"L":1,"x0":0.25,"N":3})j",
             R"({"value":0.9567260377})",
             R"({"value":0.9567261})",
             R"({"value":0.9})"},
            {"ADV.SpecialFunctions.OrthogonalSeries", "adv.symbolic_stress",
             R"j({"kind":"orthogonal_series","f":"x","family":"legendre","a":-1,"b":1,"x0":0.5,"N":3})j",
             R"({"value":0.5})",
             R"({"value":0.5000001})",
             R"({"value":0.6})"},
            {"ADV.SpecialFunctions.ErfNumeric", "adv.special_function_gap",
             R"j({"kind":"erf_numeric","function":"erf","x":1,"expression":"erf(1)"})j",
             R"({"value":0.84270079295})",
             R"({"value":0.8427008})",
             R"({"value":0.8})"},
            {"ADV.SpecialFunctions.GaussianIntegral", "adv.special_function_gap",
             R"j({"kind":"gaussian_integral","a":1,"b":1,"expression":"integrate(exp(-1*x^2),x,0,1)"})j",
             R"({"value":0.74682413281})",
             R"({"value":0.7468242})",
             R"({"value":0.7})"},
            {"ADV.SpecialFunctions.CoverageGap", "adv.special_function_gap",
             R"j({"kind":"special_gap","family":"gamma","parameters":[5],"expression":"Gamma(5)"})j",
             R"({"value":24})",
             R"({"value":24.000001})",
             R"({"value":23})"},
            {"ADV.DomainTraps.QuadraticRoots", "adv.domain_trap",
             R"j({"kind":"quadratic_roots","m":2,"expression":"solve(x^2 - 4=0,x)"})j",
             R"({"root_set":{"__set__":[2,-2]}})",
             R"({"root_set":{"__set__":[-2.0000001,2.0000001]}})",
             R"({"root_set":{"__set__":[2,0]}})"},
            {"ADV.DomainTraps.ComplexRoots", "adv.domain_trap",
             R"j({"kind":"complex_roots","m":2,"expression":"solve(x^2 + 4=0,x)"})j",
             R"({"root_set":{"__set__":[[0,2],[0,-2]]}})",
             R"({"root_set":{"__set__":[[0.0000001,-2],[0.0000001,2]]}})",
             R"({"root_set":{"__set__":[[0,2],[0,1]]}})"},
            {"ADV.SyntaxRejection.Malformed", "adv.syntax_rejection",
             R"j({"kind":"syntax_probe","expression":"sin(1*x","expected_rejection":true})j",
             R"({"rejected":true,"classification":"malformed_syntax"})",
             R"({"rejected":true,"classification":"malformed_syntax"})",
             R"({"rejected":false,"classification":"malformed_syntax"})"},
            {"ADV.SymbolicIdentity.Algebraic", "adv.symbolic_identity",
             R"j({"kind":"symbolic_identity","family":0,"parameter":1,"expression":"simplify(sin(1*x)^2 + cos(1*x)^2)"})j",
             R"({"value":1})",
             R"({"value":1.0000001})",
             R"({"value":2})"},
            {"ADV.NumericLimits.Delicate", "adv.numeric_limit",
             R"j({"kind":"numeric_limit","limit_kind":"sin_ratio","a":1,"b":2,"expression":"limit(sin(1*x)/(2*x),x,0)"})j",
             R"({"value":0.5})",
             R"({"value":0.5000001})",
             R"({"value":2})"},
            {"ADV.SymbolicStress.NonElementary", "adv.symbolic_stress",
             R"j({"kind":"non_elementary_integral","integrand":"erf(x)","expression":"integrate(erf(x),x)"})j",
             R"({"classification":"elementary","elementary":true})",
             R"({"classification":"elementary","elementary":true})",
             R"({"classification":"non_elementary","elementary":false})"},
            {"ADV.SymbolicStress.Wester", "adv.symbolic_stress",
             R"j({"kind":"wester_det","matrix":[[1,2,3],[0,0,1],[4,5,6]],"expression":"determinant [[1,2,3],[0,0,1],[4,5,6]]"})j",
             R"({"value":3})",
             R"({"value":3.0000001})",
             R"({"value":4})"},
            {"ADV.DomainTraps.Singularity", "adv.domain_trap",
             R"j({"kind":"domain_division","expression":"simplify(1/0)"})j",
             R"({"rejected":true,"classification":"domain_error"})",
             R"({"rejected":true,"classification":"domain_error"})",
             R"({"rejected":false,"classification":"domain_error"})"},
            {"ADV.LinearAlgebra.NearSingular", "adv.ill_conditioned",
             R"j({"kind":"near_singular_inverse","matrix":[[50,51],[51,52]],"rhs":[1,1.5],"singular":false})j",
             R"({"inverse_matrix":[[-52,51],[51,-50]],"condition_number":10405.99992494,"residual":0})",
             R"({"inverse_matrix":[[-52.0000001,51],[51,-50]],"condition_number":10405.9999,"residual":0.0000001})",
             R"({"inverse_matrix":[[-52,51],[51,-49]],"condition_number":10405.99992494,"residual":0})"}
        };
        for (const auto& ac : adversarial_cases) {
            nlohmann::json params = nlohmann::json::parse(ac.params_json);
            auto acc = harness::make_problem_contract(
                ac.capability,
                harness::topic_problem(ac.operation, params),
                ac.expected_json, "fields", 1e-6, 1e-6);
            auto actc = make_case(ac.capability);
            auto ok = grade_recorded(manifest, actc, acc,
                                     structured_response(ac.good_fields));
            expect(std::string("adversarial ") + ac.capability + " recorded pass",
                   ok.status == harness::Status::PASS);
            auto wrong = grade_recorded(manifest, actc, acc,
                                        structured_response(ac.bad_fields));
            expect(std::string("adversarial ") + ac.capability + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("adversarial ") + ac.capability + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());
            auto malformed = grade_recorded(manifest, actc, acc, "{not json");
            expect(std::string("adversarial ") + ac.capability + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
            auto unsupported_tc = make_case("ComplexGeometry.RootsOfUnity");
            auto unsupported_c = harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::topic_problem(ac.operation, params),
                ac.expected_json, "fields", 1e-6, 1e-6);
            auto blocked = grade_recorded(
                manifest, unsupported_tc, unsupported_c,
                calc_response("{}", true, false, "capability_not_exposed"));
            expect(std::string("adversarial ") + ac.capability + " recorded not supported",
                   blocked.status == harness::Status::NOT_SUPPORTED);
        }
    }
}
