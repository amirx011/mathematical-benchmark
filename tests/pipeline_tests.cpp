// SPDX-License-Identifier: GPL-3.0-or-later
// Pipeline integration tests: entry point and runtime/IPC checks.
#include "pipeline_test_common.hpp"

void test_recorded_pipeline();

int main(int argc, char** argv) {
    test_recorded_pipeline();

    // --- Phase 2 extension contract shapes recorded-response grading ---
    {
        nlohmann::json rules = nlohmann::json::array();
        for (const char* cap : {"ALG.factor", "ODE.growth_decay",
                                "GEO.geom_triangle_solver", "CAL.limits_finite",
                                "CAL.non_elementary_gap", "LA.sparse_solve",
                                "ALG.multivariate_unsupported"}) {
            rules.push_back({{"capability", cap}, {"state", "SUPPORTED"},
                             {"reason", "recorded Phase 2 extension contract"}});
        }
        const capability_manifest::Manifest ext_manifest =
            capability_manifest::Manifest::from_json({
                {"schema_version", "2"},
                {"engine", "fixture-extension"},
                {"rules", rules}});

        struct ExtensionResponseCase {
            const char* capability;
            const char* operation;
            const char* params_json;
            const char* expected_json;
            const char* good_fields;
            const char* bad_fields;
        };
        const ExtensionResponseCase extension_cases[] = {
            {"ALG.factor", "calc.factor",
             R"j({"expression":"x^2 - 7*x + 10","var":"x","action":"factor"})j",
             R"j({"factored":{"leading":1,"roots":[2,5]},"residual":0})j",
             R"j({"factored":{"leading":1,"roots":[2,5]},"residual":0})j",
             R"j({"factored":{"leading":1,"roots":[2,6]},"residual":0})j"},
            {"ODE.growth_decay", "ode.solve",
             R"j({"equation":"y' = k*y","unknown":"y","variable":"t","parameters":{"k":0.2,"y0":1},"initial_conditions":{"y0":1},"at":0.25})j",
             R"j({"value":1.0512710963760241,"residual":0})j",
             R"j({"value":1.0512710963760241,"residual":0})j",
             R"j({"value":2.0,"residual":0})j"},
            {"GEO.geom_triangle_solver", "geom.triangle_solve",
             R"j({"a":3,"b":4,"c":5})j",
             R"j({"value":6,"inradius":1,"perimeter":12})j",
             R"j({"value":6,"inradius":1,"perimeter":12})j",
             R"j({"value":6,"inradius":2,"perimeter":12})j"},
            {"CAL.limits_finite", "calc.limit",
             R"j({"expression":"(x^2 - 1)/(x - 1)","var":"x","point":1,"action":"limit","direction":0})j",
             R"j({"value":2,"residual":0})j",
             R"j({"value":2,"residual":0})j",
             R"j({"value":3,"residual":0})j"},
            {"CAL.non_elementary_gap", "calc.integral",
             R"j({"expression":"exp(-x^2)","var":"x","action":"integral","kind":"non_elementary","point":0.5,"explicit_numeric":false})j",
             R"j({"elementary":false,"classification":"non_elementary","value":0.7788007830714049})j",
             R"j({"elementary":false,"classification":"non_elementary","value":0.7788007830714049})j",
             R"j({"elementary":true,"classification":"non_elementary","value":0.7788007830714049})j"}
        };
        for (const auto& ec : extension_cases) {
            const nlohmann::json params = nlohmann::json::parse(ec.params_json);
            const auto contract = harness::make_problem_contract(
                ec.capability, harness::topic_problem(ec.operation, params),
                ec.expected_json, "fields", 1e-7, 1e-7);
            const auto tc = make_case(ec.capability);

            const nlohmann::json good_doc =
                {{"fields", nlohmann::json::parse(ec.good_fields)}};
            auto ok = grade_recorded(ext_manifest, tc, contract,
                                     structured_response(good_doc.dump()));
            expect(std::string("extension ") + ec.capability + " recorded pass",
                   ok.status == harness::Status::PASS);

            const nlohmann::json bad_doc =
                {{"fields", nlohmann::json::parse(ec.bad_fields)}};
            auto wrong = grade_recorded(ext_manifest, tc, contract,
                                        structured_response(bad_doc.dump()));
            expect(std::string("extension ") + ec.capability + " recorded wrong",
                   wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
            expect(std::string("extension ") + ec.capability + " wrong failure kind",
                   !wrong.engine_failure_kind.empty());

            auto malformed = grade_recorded(ext_manifest, tc, contract, "{not json");
            expect(std::string("extension ") + ec.capability + " recorded malformed",
                   malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
                   malformed.engine_failure_kind == "malformed_response");
        }

        // LA.sparse_solve: large n=64 tridiagonal COO payload (the same shape
        // emitted by the extension suite) plus vector solution output.
        const int n = 64;
        std::vector<double> x(n), b(n, 0.0);
        for (int i = 0; i < n; ++i) x[i] = std::sin(0.5 * (i + 1));
        for (int i = 0; i < n; ++i) {
            b[i] = 3.0 * x[i];
            if (i > 0) b[i] -= x[i - 1];
            if (i + 1 < n) b[i] -= x[i + 1];
        }
        std::ostringstream coo;
        coo << std::setprecision(12);
        int coo_lines = 0;
        for (int r = 1; r <= n; ++r) {
            coo << r << " " << r << " " << 3.0 << "\n";
            ++coo_lines;
            if (r < n) {
                coo << r << " " << (r + 1) << " " << -1.0 << "\n";
                coo << (r + 1) << " " << r << " " << -1.0 << "\n";
                coo_lines += 2;
            }
        }
        const std::string coo_text = coo.str();
        expect("LA.sparse_solve stress COO payload above binary threshold",
               coo_text.size() >= 512 && coo_lines == 190);
        nlohmann::json xj = nlohmann::json::array();
        nlohmann::json bj = nlohmann::json::array();
        double norm = 0.0;
        for (int i = 0; i < n; ++i) {
            xj.push_back(x[i]);
            bj.push_back(b[i]);
            norm += x[i] * x[i];
        }
        norm = std::sqrt(norm);
        const nlohmann::json sparse_expected = {
            {"solution", xj}, {"error", 0.0}, {"value", norm}};
        const auto sparse_contract = harness::make_problem_contract(
            "LA.sparse_solve",
            harness::topic_problem("linalg.sparse_solve",
                                   {{"matrix", coo_text}, {"rhs", bj}, {"n", n}}),
            sparse_expected.dump(), "fields", 1e-8, 1e-8);
        const auto sparse_tc = make_case("LA.sparse_solve");
        expect("LA.sparse_solve contract params carry stress COO",
               sparse_contract.problem.params["matrix"].get<std::string>().size() >= 512 &&
               sparse_contract.problem.params["n"].get<int>() == n);
        auto sparse_good = grade_recorded(
            ext_manifest, sparse_tc, sparse_contract,
            structured_response(nlohmann::json{{"fields", sparse_expected}}.dump()));
        expect("LA.sparse_solve stress recorded pass",
               sparse_good.status == harness::Status::PASS);
        nlohmann::json wrong_fields = sparse_expected;
        wrong_fields["solution"][0] = wrong_fields["solution"][0].get<double>() + 0.5;
        auto sparse_wrong = grade_recorded(
            ext_manifest, sparse_tc, sparse_contract,
            structured_response(nlohmann::json{{"fields", wrong_fields}}.dump()));
        expect("LA.sparse_solve stress recorded wrong",
               sparse_wrong.status == harness::Status::WRONG_ENGINE_ANSWER);
        auto sparse_malformed =
            grade_recorded(ext_manifest, sparse_tc, sparse_contract, "{not json");
        expect("LA.sparse_solve stress recorded malformed",
               sparse_malformed.status == harness::Status::WRONG_ENGINE_ANSWER &&
               sparse_malformed.engine_failure_kind == "malformed_response");

        // Unsupported extension contract: even a structurally valid answer
        // must stay NOT_SUPPORTED with the explicit reason preserved.
        const nlohmann::json unsup_params = {
            {"equations", nlohmann::json::array({"x + y = 3", "x*y = 2"})},
            {"variables", nlohmann::json::array({"x", "y"})},
            {"expected_display", "unsupported_expected"}};
        const nlohmann::json unsup_expected = {
            {"unsupported", true},
            {"classification", "unsupported_expected"},
            {"reason", "general multivariate nonlinear solve must report explicit unsupported"}};
        auto unsup_contract = harness::make_problem_contract(
            "ALG.multivariate_unsupported",
            harness::topic_problem("calc.solve_system", unsup_params),
            unsup_expected.dump(), "fields", 1e-8, 1e-8);
        const std::string unsup_reason =
            "multivariate_unsupported cases require an explicit unsupported signal "
            "instead of a returned solution set";
        unsup_contract =
            harness::unsupported_contract(std::move(unsup_contract), unsup_reason);
        const auto unsup_tc = make_case("ALG.multivariate_unsupported");
        auto unsup_result = grade_recorded(
            ext_manifest, unsup_tc, unsup_contract,
            structured_response(
                nlohmann::json{{"fields", unsup_expected}}.dump()));
        expect("extension unsupported contract recorded not supported",
               unsup_result.status == harness::Status::NOT_SUPPORTED);
        expect("extension unsupported contract state NOT_EXPOSED",
               unsup_result.engine_capability_state.rfind("NOT_EXPOSED", 0) == 0);
        expect("extension unsupported contract preserves reason",
               unsup_result.engine_capability_state.find(unsup_reason) !=
                   std::string::npos &&
               unsup_result.engine_evidence.find(unsup_reason) != std::string::npos);
        expect("extension unsupported contract no failure kind",
               unsup_result.engine_failure_kind.empty());
        auto unsup_malformed = grade_recorded(
            ext_manifest, unsup_tc, unsup_contract, "{not json");
        expect("extension unsupported contract malformed still not supported",
               unsup_malformed.status == harness::Status::NOT_SUPPORTED);
    }

    // --- Runner evaluate_case status paths (offline fake engine) ---
    {
        FakeEngine fake;
        harness::TestCase tc = make_case();
        tc.fn = []() -> harness::Outcome { throw harness::ValidationError("local mismatch"); };
        auto r = runner::evaluate_case(tc, fake, 0);
        expect("local failure -> FAIL", r.status == harness::Status::FAIL);
        expect("local failure serialization", harness::status_name(r.status) == "FAIL");
        expect("local failure engine skipped", r.engine_capability_state == "skipped");

        harness::TestCase tci = make_case();
        tci.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        r = runner::evaluate_case(tci, fake, 0);
        expect("missing contract -> INVALID_TEST", r.status == harness::Status::INVALID_TEST);

        harness::TestCase tcb = make_case();
        tcb.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        tcb.contract_fn = []() -> harness::ProblemContract {
            auto c = linear_contract();
            c.oracle.expected_json = "{bad";
            return c;
        };
        r = runner::evaluate_case(tcb, fake, 0);
        expect("malformed contract -> INVALID_TEST", r.status == harness::Status::INVALID_TEST);

        harness::TestCase tcs = make_case("ODEExt.DelayDifferential");
        tcs.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        tcs.contract_fn = []() -> harness::ProblemContract {
            return harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::calc_problem(""), "1", "exact");
        };
        r = runner::evaluate_case(tcs, fake, 0);
        expect("unsupported execute -> not supported",
               r.status == harness::Status::NOT_SUPPORTED);
        expect("unsupported status serialization",
               harness::status_name(r.status) == "not supported");
    }

    // --- Deterministic orthogonal generator ---
    {
        harness::Rng a = harness::rng_for("orthogonality-test");
        harness::Rng b = harness::rng_for("orthogonality-test");
        Eigen::MatrixXd q1 = la::rand_orthogonal(a, 4);
        Eigen::MatrixXd q2 = la::rand_orthogonal(b, 4);
        expect("rand_orthogonal deterministic across same seed",
               (q1 - q2).norm() == 0.0);
        expect("rand_orthogonal orthogonality error < 1e-12",
               (q1.transpose() * q1 - Eigen::MatrixXd::Identity(4, 4)).norm() < 1e-12);
    }

    // --- Native plugin loader ---
    if (argc > 1) {
        std::string error;
        std::shared_ptr<void> holder;
        auto plugin = engine::load_engine_library(argv[1], error, holder);
        expect("plugin loads", plugin != nullptr);
        if (plugin) {
            expect("plugin id", plugin->id() == "plugin-mock");
            expect("plugin version", plugin->version() == "plugin-1.0");
            expect("plugin bridge version", plugin->bridge_version() == "plugin-bridge-1.0");
            std::string hs;
            expect("plugin handshake", plugin->handshake(hs));
            expect("plugin manifest supported",
                   plugin->manifest().resolve("A1.1_linear_equations").supported());
            auto resp = plugin->solve(harness::calc_problem("1+1"), 100);
            expect("plugin solve not supported",
                   resp.status == engine::EngineResponse::Status::NotSupported);
            expect("plugin route preserved", resp.route == "calc.evaluate");
        }
        std::string missing_error;
        std::shared_ptr<void> missing_holder;
        auto missing = engine::load_engine_library("/no/such/plugin.so", missing_error, missing_holder);
        expect("missing plugin rejected", missing == nullptr && !missing_error.empty());
    }

    // --- Dual-channel IPC: binary dense/vector/CSR frames + JSONL fallback ---
    {
        const std::string probe = capability_manifest::find_repo_path(
            "tests/fixtures/binary_probe_engine.py");
        const std::string manifest_path = capability_manifest::find_repo_path(
            "tests/fixtures/sample_manifest.json");
        const std::string cmd = "python3 " + probe;
        engine::SubprocessAdapter ad("probe", cmd, manifest_path);
        std::string hs_err;
        expect("binary probe handshake ok", ad.handshake(hs_err));
        expect("binary probe bridge version",
               ad.bridge_version() == "binary-probe-bridge-1.0");
        expect("binary probe engine version",
               ad.version() == "binary-probe-1.0");

        nlohmann::json rows = nlohmann::json::array();
        double expected_sum = 0.0;
        for (int i = 0; i < 32; ++i) {
            nlohmann::json row = nlohmann::json::array();
            for (int j = 0; j < 32; ++j) {
                const double v = (i * 32 + j) * 0.5;
                row.push_back(v);
                expected_sum += v;
            }
            rows.push_back(row);
        }
        std::string csv;
        for (int i = 0; i < 32; ++i) {
            if (i) csv += "; ";
            for (int j = 0; j < 32; ++j) {
                if (j) csv += ", ";
                const double v = (i * 32 + j) * 0.5;
                csv += std::to_string(v);
            }
        }
        harness::ProblemSpec dense_prob;
        dense_prob.test_id = "probe-dense-1";
        dense_prob.capability_id = "D1.1_matrix_multiplication";
        dense_prob.operation = "probe.echo_matrix";
        dense_prob.params = {{"matrix", csv}};
        auto resp = ad.solve(dense_prob, 5000);
        expect("binary dense request ok",
               resp.status == engine::EngineResponse::Status::Ok);
        expect("binary dense request transport",
               resp.normalized_answer.value("transport", "") == "binary");
        expect("binary dense response matrix decoded",
               resp.normalized_answer.contains("matrix") &&
               resp.normalized_answer["matrix"].is_array() &&
               resp.normalized_answer["matrix"].size() == 32 &&
               resp.normalized_answer["matrix"][0].size() == 32 &&
               std::fabs(resp.normalized_answer["matrix"][17][9].get<double>() -
                         (17 * 32 + 9) * 0.5) < 1e-9);
        expect("binary dense response sum",
               std::fabs(resp.normalized_answer.value("sum", -1.0) -
                         expected_sum) < 1e-6);

        // JSON-array dense input must also take the binary frame path.
        dense_prob.test_id = "probe-dense-2";
        dense_prob.operation = "probe.dense_sum";
        dense_prob.params = {{"matrix", rows}};
        resp = ad.solve(dense_prob, 5000);
        expect("binary JSON-array matrix ok",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "binary" &&
               std::fabs(resp.normalized_answer.value("sum", -1.0) -
                         expected_sum) < 1e-6);

        // Large 1-D vector (>= 256 cells) -> dense_vector frame, echoed back.
        nlohmann::json vec = nlohmann::json::array();
        double vec_sum = 0.0;
        for (int i = 0; i < 300; ++i) {
            vec.push_back(i * 0.25);
            vec_sum += i * 0.25;
        }
        harness::ProblemSpec vec_prob;
        vec_prob.test_id = "probe-vec";
        vec_prob.capability_id = "D1.1_matrix_multiplication";
        vec_prob.operation = "probe.dense_vector";
        vec_prob.params = {{"vector", vec}};
        resp = ad.solve(vec_prob, 5000);
        expect("binary vector request/response round-trip",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "binary" &&
               resp.normalized_answer.contains("vector") &&
               resp.normalized_answer["vector"].size() == 300 &&
               std::fabs(resp.normalized_answer["vector"][299].get<double>() -
                         299 * 0.25) < 1e-9 &&
               std::fabs(resp.normalized_answer.value("sum", -1.0) - vec_sum) < 1e-6);

        // Sparse COO input >512 chars -> CSR binary frame for linalg.sparse_solve.
        std::string coo;
        auto add_coo = [&](int r, int c, double v) {
            if (!coo.empty()) coo += "\n";
            coo += std::to_string(r) + " " + std::to_string(c) + " " +
                   std::to_string(v);
        };
        for (int r = 1; r <= 30; ++r) {
            add_coo(r, r, 4.0);
            if (r < 30) {
                add_coo(r, r + 1, -1.0);
                add_coo(r + 1, r, -1.0);
            }
        }
        harness::ProblemSpec csr_prob;
        csr_prob.test_id = "probe-csr";
        csr_prob.capability_id = "D5.3_conjugate_gradient_sparse";
        csr_prob.operation = "linalg.sparse_solve";
        csr_prob.params = {{"matrix", coo}, {"rhs", "1, 1"}};
        resp = ad.solve(csr_prob, 5000);
        expect("binary CSR request transport",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.contains("fields") &&
               resp.normalized_answer["fields"].value("transport", "") == "binary");
        expect("binary CSR dimensions and nnz",
               resp.normalized_answer["fields"]["shape"].size() == 2 &&
               resp.normalized_answer["fields"]["shape"][0].get<int>() == 30 &&
               resp.normalized_answer["fields"]["shape"][1].get<int>() == 30 &&
               resp.normalized_answer["fields"].value("nnz", 0) == 88 &&
               std::fabs(resp.normalized_answer["fields"].value("sum", -1.0) -
                         62.0) < 1e-9);

        // Phase 2 LA.sparse_solve stress payload: the n=64 tridiagonal COO
        // emitted by the extension suite must also route through CSR framing.
        std::string ext_coo;
        auto add_ext_coo = [&](int r, int c, double v) {
            if (!ext_coo.empty()) ext_coo += "\n";
            std::ostringstream os;
            os << std::setprecision(12) << r << " " << c << " " << v;
            ext_coo += os.str();
        };
        for (int r = 1; r <= 64; ++r) {
            add_ext_coo(r, r, 3.0);
            if (r < 64) {
                add_ext_coo(r, r + 1, -1.0);
                add_ext_coo(r + 1, r, -1.0);
            }
        }
        harness::ProblemSpec ext_sparse_prob;
        ext_sparse_prob.test_id = "LA-1001";
        ext_sparse_prob.capability_id = "LA.sparse_solve";
        ext_sparse_prob.operation = "linalg.sparse_solve";
        ext_sparse_prob.params = {{"matrix", ext_coo}, {"rhs", "1, 1"}, {"n", 64}};
        resp = ad.solve(ext_sparse_prob, 5000);
        expect("LA.sparse_solve stress COO routes through CSR binary frame",
               ext_coo.size() >= 512 &&
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.contains("fields") &&
               resp.normalized_answer["fields"].value("transport", "") == "binary");
        expect("LA.sparse_solve stress CSR dimensions and nnz",
               resp.normalized_answer["fields"]["shape"].size() == 2 &&
               resp.normalized_answer["fields"]["shape"][0].get<int>() == 64 &&
               resp.normalized_answer["fields"]["shape"][1].get<int>() == 64 &&
               resp.normalized_answer["fields"].value("nnz", 0) == 190 &&
               std::fabs(resp.normalized_answer["fields"].value("sum", -1.0) -
                         66.0) < 1e-9);

        // Repeated calls exercise cursor-based read buffer compaction.
        dense_prob.test_id = "probe-dense-loop";
        dense_prob.operation = "probe.dense_sum";
        dense_prob.params = {{"matrix", rows}};
        bool loop_ok = true;
        for (int k = 0; k < 24; ++k) {
            auto r = ad.solve(dense_prob, 5000);
            if (r.status != engine::EngineResponse::Status::Ok ||
                std::fabs(r.normalized_answer.value("sum", -1.0) - expected_sum) > 1e-6) {
                loop_ok = false;
                break;
            }
        }
        expect("cursor buffer compaction across repeated binary requests", loop_ok);

        // Fallback: engine does not advertise binary_frame_v1 -> pure JSONL.
        engine::SubprocessAdapter fallback(
            "probe-jsonl", "BINARY_PROBE_NO_BINARY=1 python3 " + probe, manifest_path);
        std::string fb_err;
        expect("JSONL fallback handshake ok", fallback.handshake(fb_err));
        harness::ProblemSpec fb_prob = dense_prob;
        fb_prob.test_id = "probe-fallback";
        fb_prob.operation = "probe.echo_matrix";
        fb_prob.params = {{"matrix", csv}};
        resp = fallback.solve(fb_prob, 5000);
        expect("JSONL fallback transport",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "jsonl" &&
               resp.raw_request.find("binary_frames") == std::string::npos);
        expect("JSONL fallback large matrix decoded",
               resp.normalized_answer.contains("matrix") &&
               resp.normalized_answer["matrix"].size() == 32 &&
               std::fabs(resp.normalized_answer["matrix"][17][9].get<double>() -
                         (17 * 32 + 9) * 0.5) < 1e-9);
    }

    // --- Status serialization ---
    expect("pass label", harness::status_name(harness::Status::PASS) == "pass");
    expect("Crash label", harness::status_name(harness::Status::CRASH) == "Crash");
    expect("OOM label", harness::status_name(harness::Status::OOM) == "OOM");
    expect("Crash hard failure", harness::status_is_hard_failure(harness::Status::CRASH));
    expect("OOM hard failure", harness::status_is_hard_failure(harness::Status::OOM));
    expect("not supported label",
           harness::status_name(harness::Status::NOT_SUPPORTED) == "not supported");
    expect("wrong engine answer label",
           harness::status_name(harness::Status::WRONG_ENGINE_ANSWER) == "wrong engine answer");
    expect("ERROR label", harness::status_name(harness::Status::ERROR) == "ERROR");
    expect("TIMEOUT label", harness::status_name(harness::Status::TIMEOUT) == "TIMEOUT");
    expect("FAIL label", harness::status_name(harness::Status::FAIL) == "FAIL");
    expect("INVALID_TEST label",
           harness::status_name(harness::Status::INVALID_TEST) == "INVALID_TEST");

    // --- Exit-code policy ---
    expect("exit 2 when selector matches nothing",
           harness::exit_code_for(0, 0) == 2);
    expect("exit 0 for pass/not supported only",
           harness::exit_code_for(10, 0) == 0);
    expect("exit 1 on local FAIL", harness::exit_code_for(10, 1) == 1);
    expect("exit 1 on wrong engine answer", harness::exit_code_for(10, 1) == 1);
    expect("FAIL is hard failure",
           harness::status_is_hard_failure(harness::Status::FAIL));
    expect("ERROR is hard failure",
           harness::status_is_hard_failure(harness::Status::ERROR));
    expect("TIMEOUT is hard failure",
           harness::status_is_hard_failure(harness::Status::TIMEOUT));
    expect("INVALID_TEST is hard failure",
           harness::status_is_hard_failure(harness::Status::INVALID_TEST));
    expect("wrong engine answer is hard failure",
           harness::status_is_hard_failure(harness::Status::WRONG_ENGINE_ANSWER));
    expect("pass is not hard failure",
           !harness::status_is_hard_failure(harness::Status::PASS));
    expect("not supported is not hard failure",
           !harness::status_is_hard_failure(harness::Status::NOT_SUPPORTED));

    std::cout << "Pipeline checks: " << checks - failures << "/" << checks << " passed\n";
    return failures ? 1 : 0;
}
