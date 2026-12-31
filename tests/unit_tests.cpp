// SPDX-License-Identifier: GPL-3.0-or-later
// Unit tests: core comparator/manifest checks and test entry point.
#include "unit_test_common.hpp"

void test_unit_extended();

void test_unit_core() {
    using namespace answer_compare;

    // Exact scalar / rational.
    expect_eq("exact rational pass",
              compare("1.5", answer("3/2"), "exact_rational", 1e-12, 1e-12).match, true);
    expect_eq("exact rational wrong",
              compare("2", answer("3/2"), "exact_rational", 1e-12, 1e-12).match, false);

    // Root sets (unordered, complex pairs).
    expect_eq("root_set unordered pass",
              compare("[[1,2],[-2,0]]",
                      "{\"finite_solutions\":[\"-2\",\"1+2*i\"]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set cardinality wrong",
              compare("[-2,1]", "{\"finite_solutions\":[\"-2\"]}",
                      "root_set", 1e-8, 1e-8).match, false);
    expect_eq("root_set mixed real and complex pairs pass",
              compare("[4,[-3,2],[-3,-2]]",
                      "{\"finite_solutions\":[\"-3 - 2*i\",\"-3 + 2*i\",\"4\"]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set mixed complex scalar expression pass",
              compare("[4,[-2,2],[-2,-2]]",
                      "{\"finite_solutions\":[\"2*(-1 + i)\",\"-2 - 2*i\",\"4\"]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set mixed wrong imaginary part",
              compare("[4,[-3,2],[-3,-2]]",
                      "{\"finite_solutions\":[\"-3 - 2*i\",\"-3 + 3*i\",\"4\"]}",
                      "root_set", 1e-8, 1e-8).match, false);

    // Interval sets including open/closed flags.
    expect_eq("interval pass",
              compare("\"(-4, 1) U (3, inf)\"",
                      answer("(-4, 1) U (3, oo)"), "interval_set", 1e-9, 1e-9).match, true);

    // Named values: fractions, sqrt, vector, strings, deg units.
    std::string geo = answer("area = 6", "[\"G = (4/3, 1)\", \"R = 2*sqrt(5)\", "
                             "\"angle = 36.87 deg\", \"location = inside\"]");
    expect_eq("named_values pass",
              compare("{\"area\":6,\"G\":[1.3333333333333333,1],\"R\":4.47213595499958,"
                      "\"angle\":36.87,\"location\":\"inside\"}",
                      geo, "named_values", 1e-6, 1e-6).match, true);
    expect_eq("named_values wrong field",
              compare("{\"area\":7}", geo, "named_values", 1e-6, 1e-6).match, false);

    // Symbolic sampling: equivalent expressions and wrong expression.
    std::string samples = "[";
    const double xs[] = {0.2, 0.5, 0.9, 1.3};
    for (int i = 0; i < 4; ++i) {
        if (i) samples += ",";
        samples += "{\"vars\":{\"x\":" + std::to_string(xs[i]) + "},\"value\":1.0}";
    }
    samples += "]";
    expect_eq("symbolic samples identity pass",
              compare(samples, answer("sin(x)^2 + cos(x)^2"), "symbolic_samples", 1e-7, 1e-7).match, true);
    expect_eq("symbolic samples wrong",
              compare(samples, answer("sin(x)^2 - cos(x)^2"), "symbolic_samples", 1e-7, 1e-7).match, false);

    // Antiderivative up to additive constant.
    std::string anti = "[";
    for (int i = 0; i < 4; ++i) {
        if (i) anti += ",";
        anti += "{\"vars\":{\"x\":" + std::to_string(xs[i]) + "},\"value\":" +
                std::to_string(std::sin(xs[i]) * std::sin(xs[i])) + "}";
    }
    anti += "]";
    expect_eq("symbolic up to constant pass",
              compare(anti, answer("-cos(x)^2"), "symbolic_samples_up_to_constant", 1e-6, 1e-6).match, true);

    // Matrix tolerance with rational entries.
    expect_eq("matrix pass",
              compare("[[0.6,-0.2],[-0.2,0.4]]",
                      answer("A^{-1} = [[3/5, -1/5]; [-1/5, 2/5]]"),
                      "matrix_tol", 1e-8, 1e-8).match, true);
    expect_eq("matrix shape mismatch",
              compare("[[0.6,-0.2],[-0.2,0.4]]", answer("[[3/5, -1/5]]"),
                      "matrix_tol", 1e-8, 1e-8).match, false);

    // QR decomposition invariant.
    std::string qr_answer = answer("Q = [[3/5, -4/5]; [4/5, 3/5]], R = [[5, 0]; [0, 2]]");
    expect_eq("qr invariant pass",
              compare("[[3,-1.6],[4,1.2]]", qr_answer, "qr_invariant", 1e-6, 1e-6).match, true);
    expect_eq("qr invariant wrong A",
              compare("[[3,0],[4,1]]", qr_answer, "qr_invariant", 1e-6, 1e-6).match, false);

    // SVD invariant.
    std::string svd_answer = answer("", "[\"U = [[1, 0]; [0, 1]]\", \"S = [[3, 0]; [0, 2]]\", "
                                       "\"V = [[1, 0]; [0, 1]]\"]");
    expect_eq("svd invariant pass",
              compare("[[3,0],[0,2]]", svd_answer, "svd_invariant", 1e-6, 1e-6).match, true);
    expect_eq("svd invariant wrong A",
              compare("[[3,0],[0,1]]", svd_answer, "svd_invariant", 1e-6, 1e-6).match, false);

    // Capability manifest decisions and serialization (neutral fixture).
    const auto& manifest = neutral_manifest();
    expect_eq("manifest delay differential supported",
              manifest.resolve("ODEExt.DelayDifferential", 0).supported(), true);
    expect_eq("manifest linear supported",
              manifest.resolve("A1.1_linear_equations", 0).supported(), true);
    expect_eq("manifest D6 exact rational supported",
              manifest.resolve("D6.1_gmp_rational_arithmetic", 0).supported(), true);
    expect_eq("manifest A7.6 log identity supported",
              manifest.resolve("A7.6_log_complex_equivalence", 0).supported(), true);
    expect_eq("manifest A8.6 divergent geometric supported",
              manifest.resolve("A8.6_convergence_divergence#divergent_geometric", 0).supported(), true);
    expect_eq("manifest A8.6 divergent p-series supported",
              manifest.resolve("A8.6_convergence_divergence#divergent_p_series", 0).supported(), true);
    expect_eq("manifest complex matrix power supported",
              manifest.resolve("ComplexLinearAlgebra.MatrixFunctions#integer_power", 0).supported(), true);
    expect_eq("manifest complex SVD still not exposed",
              manifest.resolve("ComplexLinearAlgebra.Decompositions#complex_svd", 0).state ==
                  capability_manifest::State::NotExposed, true);
    expect_eq("manifest roots of unity still not exposed",
              manifest.resolve("ComplexGeometry.RootsOfUnity", 0).state ==
                  capability_manifest::State::NotExposed, true);
    expect_eq("manifest B5.3 still not exposed",
              manifest.resolve("B5.3_nonlinear_second_order", 0).state ==
                  capability_manifest::State::NotExposed, true);
    expect_eq("manifest unknown not implemented",
              manifest.resolve("NoSuchCategory", 0).supported(), false);
    expect_eq("manifest serialization",
              capability_manifest::state_name(capability_manifest::State::NotExposed) == "NOT_EXPOSED", true);
    expect_eq("schema version exists", std::string(capability_manifest::schema_version()) == "2", true);


    // --- Additional comparator edge cases ---
    // Flat real root list is not interpreted as one complex pair.
    expect_eq("root_set flat reals pass",
              compare("[1,-2]", "{\"finite_solutions\":[\"1\",\"-2\"]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set flat reals not complex pair",
              compare("[1,-2]", "{\"finite_solutions\":[\"1-2*i\"]}",
                      "root_set", 1e-8, 1e-8).match, false);

    // Complex expressions from sqrt/fractions/LaTeX.
    expect_eq("root_set complex sqrt pass",
              compare("[[0.5,0.8660254037844386],[0.5,-0.8660254037844386]]",
                      "{\"finite_solutions\":[\"1/2 + sqrt(3)/2*i\",\"1/2 - sqrt(3)/2*i\"]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set LaTeX set pass",
              compare("[[2,0],[2,0]]",
                      "{\"solution\":\"\\\\{2,\\\\ 2\\\\}\"}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set empty set pass",
              compare("[]", "{\"finite_solutions\":[]}",
                      "root_set", 1e-8, 1e-8).match, true);
    expect_eq("root_set empty set not equal nonempty",
              compare("[]", "{\"finite_solutions\":[\"0\"]}",
                      "root_set", 1e-8, 1e-8).match, false);

    // Intervals open vs closed boundary.
    expect_eq("interval closed mismatch",
              compare("\"(-4, 1) U (3, inf)\"",
                      answer("[-4, 1) U (3, oo)"), "interval_set", 1e-9, 1e-9).match, false);

    // Matrix parsing variants and named field with parentheses.
    expect_eq("matrix spaced rows pass",
              compare("[[1,2],[3,4]]",
                      answer("M = [[1, 2], [3, 4]]"), "matrix_tol", 1e-9, 1e-9).match, true);
    expect_eq("matrix LaTeX pmatrix pass",
              compare("[[1,2],[3,4]]",
                      answer("M = \\begin{pmatrix}1 & 2 \\\\ 3 & 4\\end{pmatrix}"),
                      "matrix_tol", 1e-9, 1e-9).match, true);
    expect_eq("named rank parenthesized key pass",
              compare("{\"rank(A)\":2,\"nullity(A)\":1}",
                      answer("rank(A) = 2, nullity(A) = 1"), "named_values", 1e-8, 1e-8).match, true);

    // Default scalar comparator must not scan unrelated functions entries.
    std::string multi = answer("area = 6", "[\"unrelated = 7\", \"other = 9\"]");
    expect_eq("default scalar direct pass",
              compare("6", multi, "real_tol", 1e-8, 1e-8).match, true);
    expect_eq("default scalar ignoring unrelated functions",
              compare("7", multi, "real_tol", 1e-8, 1e-8).match, false);

    // Decomposition invariants beyond QR/SVD.
    std::string eig_ans = answer("P = [[1, 1]; [1, -1]], D = [[3, 0]; [0, 1]]");
    expect_eq("eigen invariant pass",
              compare("[[2,1],[1,2]]", eig_ans, "eigen_invariant", 1e-7, 1e-7).match, true);
    expect_eq("eigen invariant wrong A",
              compare("[[2,0],[0,2]]", eig_ans, "eigen_invariant", 1e-7, 1e-7).match, false);
    std::string lu_ans = answer("L = [[1,0],[2,1]], U = [[3,1],[0,2]]");
    expect_eq("lu invariant pass",
              compare("[[3,1],[6,4]]", lu_ans, "lu_invariant", 1e-8, 1e-8).match, true);
    std::string polar_ans = answer("U = [[0, -1]; [1, 0]], P = [[2, 0]; [0, 1]]");
    expect_eq("polar invariant pass",
              compare("[[0,-1],[2,0]]", polar_ans, "polar_invariant", 1e-8, 1e-8).match, true);
    std::string pinv_ans = answer("A^+ = [[0.5, 0], [0, 0.25]]");
    expect_eq("pseudoinverse invariant pass",
              compare("{\"op\":\"pseudoinverse\",\"matrix\":[[2,0],[0,4]]}",
                      pinv_ans, "decomposition_invariant", 1e-8, 1e-8).match, true);
    expect_eq("pseudoinverse invariant wrong",
              compare("{\"op\":\"pseudoinverse\",\"matrix\":[[2,0],[0,4]]}",
                      answer("A^+ = [[0.5, 0], [0, 0.5]]"),
                      "decomposition_invariant", 1e-8, 1e-8).match, false);

    // Large matrices (> 64) use Eigen multiplication plus Freivalds residuals.
    {
        const int n = 80;
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
        std::vector<std::vector<double>> B(n, std::vector<double>(n, 0.0));
        std::vector<std::vector<double>> C(n, std::vector<double>(n, 0.0));
        for (int i = 0; i < n; ++i) {
            A[i][i] = 2.0;
            B[i][i] = 3.0;
            C[i][i] = 6.0;
        }
        nlohmann::json exp = {{"op", "product"}, {"matrix", A}, {"matrix_b", B}};
        std::string bad = answer("C = " + nlohmann::json(C).dump());
        std::string good = answer("C = " + nlohmann::json(C).dump());
        expect_eq("large matrix product invariant pass",
                  compare(exp.dump(), good, "decomposition_invariant", 1e-8, 1e-8).match,
                  true);
        C[n - 1][n - 1] = 7.0;
        bad = answer("C = " + nlohmann::json(C).dump());
        expect_eq("large matrix product invariant rejects wrong entry",
                  compare(exp.dump(), bad, "decomposition_invariant", 1e-8, 1e-8).match,
                  false);

        // Large diagonal pseudoinverse: the reconstructed residual checks all
        // four Penrose identities via Freivalds runs.
        nlohmann::json diag = nlohmann::json::array();
        nlohmann::json pinv = nlohmann::json::array();
        for (int i = 0; i < n; ++i) {
            nlohmann::json row = nlohmann::json::array();
            nlohmann::json prow = nlohmann::json::array();
            for (int j = 0; j < n; ++j) {
                row.push_back(i == j ? 2.0 : 0.0);
                prow.push_back(i == j ? 0.5 : 0.0);
            }
            diag.push_back(row);
            pinv.push_back(prow);
        }
        std::string pinv_ans = answer("A^+ = " + pinv.dump());
        std::string pinv_exp = nlohmann::json({{"op", "pseudoinverse"}, {"matrix", diag}}).dump();
        expect_eq("large pseudoinverse invariant pass",
                  compare(pinv_exp, pinv_ans, "decomposition_invariant", 1e-8, 1e-8).match,
                  true);
        pinv[n - 1][n - 1] = 0.75;
        std::string bad_pinv_ans = answer("A^+ = " + pinv.dump());
        expect_eq("large pseudoinverse invariant rejects wrong entry",
                  compare(pinv_exp, bad_pinv_ans, "decomposition_invariant", 1e-8, 1e-8).match,
                  false);

        // Large root multiset: verifies the bucket/sort matching path.
        nlohmann::json expected_roots = nlohmann::json::array();
        nlohmann::json got_roots = nlohmann::json::array();
        for (int i = 0; i < 512; ++i) {
            expected_roots.push_back(static_cast<double>(i) * 0.25);
            got_roots.push_back(static_cast<double>(511 - i) * 0.25);
        }
        expect_eq("large root_set multiset pass",
                  compare(expected_roots.dump(), answer(got_roots.dump()),
                          "root_set", 1e-8, 1e-8).match, true);
        got_roots[17] = 12345.0;
        expect_eq("large root_set multiset rejects missing value",
                  compare(expected_roots.dump(), answer(got_roots.dump()),
                          "root_set", 1e-8, 1e-8).match, false);
    }

    // Bad decomposition answers must be rejected by invariants.
    expect_eq("lu invariant rejects L=I,U=A for non-upper A",
              compare("{\"op\":\"lu\",\"matrix\":[[3,1],[6,4]]}",
                      answer("L = [[1, 0]; [0, 1]], U = [[3, 1]; [6, 4]]"),
                      "decomposition_invariant", 1e-8, 1e-8).match, false);
    expect_eq("polar invariant rejects U=I,P=A for indefinite A",
              compare("{\"op\":\"polar\",\"matrix\":[[1,2],[2,1]]}",
                      answer("U = [[1, 0]; [0, 1]], P = [[1, 2]; [2, 1]]"),
                      "decomposition_invariant", 1e-8, 1e-8).match, false);
    expect_eq("diagonalize invariant rejects P=0",
              compare("{\"op\":\"diagonalize\",\"matrix\":[[2,1],[1,2]]}",
                      answer("P = [[0, 0]; [0, 0]], D = [[3, 0]; [0, 1]]"),
                      "decomposition_invariant", 1e-8, 1e-8).match, false);

    // Complex Schur decomposition for a real matrix with complex eigenvalues.
    std::string schur_real_ans = answer(
        "", "[\"Q = [[0.7071067811865476, 0.7071067811865476], "
        "[-0.7071067811865476*i, 0.7071067811865476*i]]\", "
        "\"T = [[i, 0]; [0, -i]]\"]");
    expect_eq("complex schur invariant accepts real matrix with complex eigenvalues",
              compare("{\"op\":\"schur\",\"matrix\":[[0,-1],[1,0]]}",
                      schur_real_ans, "decomposition_invariant", 1e-7, 1e-7).match, true);
    expect_eq("complex schur invariant rejects non-upper T",
              compare("{\"op\":\"schur\",\"matrix\":[[0,-1],[1,0]]}",
                      answer("Q = [[0.7071067811865476, 0.7071067811865476], "
                             "[-0.7071067811865476*i, 0.7071067811865476*i]], "
                             "T = [[i, 0]; [1, -i]]"),
                      "decomposition_invariant", 1e-7, 1e-7).match, false);

    // Strict symbolic evaluation: unknown variables and sign-sensitive funcs.
    std::string x_plus_073 = "[";
    const double svals[] = {-1.2, -0.4, 0.3, 1.1};
    for (int i = 0; i < 4; ++i) {
        if (i) x_plus_073 += ",";
        double val = svals[i] + 0.73;
        x_plus_073 += "{\"vars\":{\"x\":" + std::to_string(svals[i]) +
                      "},\"value\":" + std::to_string(val) + "}";
    }
    x_plus_073 += "]";
    expect_eq("symbolic samples reject unknown variable foo",
              compare(x_plus_073, answer("x + foo"), "symbolic_samples", 1e-7, 1e-7).match, false);
    expect_eq("symbolic samples accept known numeric coefficient",
              compare(x_plus_073, answer("x + 0.73"), "symbolic_samples", 1e-7, 1e-7).match, true);
    std::string abs_samples = "[{\"vars\":{\"x\":-1.0},\"value\":1.0},"
                              "{\"vars\":{\"x\":1.0},\"value\":1.0},"
                              "{\"vars\":{\"x\":0.5},\"value\":0.5}]";
    expect_eq("symbolic samples distinguish abs(x) from x",
              compare(abs_samples, answer("abs(x)"), "symbolic_samples", 1e-7, 1e-7).match, true);
    expect_eq("symbolic samples reject x when expected abs(x)",
              compare(abs_samples, answer("x"), "symbolic_samples", 1e-7, 1e-7).match, false);

    // Preserve multi-part core output string while extracting its matrix.
    expect_eq("multi-part core output preserves matrix extraction",
              compare("[[1,0],[0,1]]",
                      answer("X = [[1, 0], [0, 1]], residual = 0.0"),
                      "matrix_tol", 1e-9, 1e-9).match, true);

    // Tolerance boundary behavior.
    expect_eq("tolerance boundary pass",
              compare("1.0", answer("1.000001"), "real_tol", 1e-6, 0.0).match, true);
    expect_eq("tolerance boundary fail",
              compare("1.0", answer("1.000002"), "real_tol", 1e-6, 0.0).match, false);

    // Symbolic samples wrong sign / extra factor.
    expect_eq("symbolic samples wrong factor",
              compare(samples, answer("2*(sin(x)^2 + cos(x)^2)"), "symbolic_samples", 1e-7, 1e-7).match, false);


    // Complex scalar/matrix/vector comparators and parsing.
    expect_eq("complex scalar pass",
              compare("\"3+4*i\"", answer("3 + 4*i"), "complex_tol", 1e-8, 1e-8).match, true);
    expect_eq("complex scalar wrong",
              compare("\"3+4*i\"", answer("3 - 4*i"), "complex_tol", 1e-8, 1e-8).match, false);
    std::string cmat_ans = answer("A = [[1+2*i, 3-i]; [0, 2+i]]");
    std::string cmat_exp = "[[[1,2],[3,-1]],[[0,0],[2,1]]]";
    expect_eq("complex matrix comparator pass",
              compare(cmat_exp, cmat_ans, "complex_matrix_tol", 1e-8, 1e-8).match, true);
    expect_eq("complex matrix auto pass",
              compare(cmat_exp, cmat_ans, "matrix_tol", 1e-8, 1e-8).match, true);
    expect_eq("complex matrix wrong",
              compare("[[[1,2],[3,-1]],[[0,0],[2,2]]]", cmat_ans,
                      "complex_matrix_tol", 1e-8, 1e-8).match, false);
    std::string cvec_ans = answer("x = (1+2*i, 3-4*i)");
    std::string cvec_exp = "[[1,2],[3,-4]]";
    expect_eq("complex vector comparator pass",
              compare(cvec_exp, cvec_ans, "complex_vector_tol", 1e-8, 1e-8).match, true);
    expect_eq("complex vector auto pass",
              compare(cvec_exp, cvec_ans, "vector_tol", 1e-8, 1e-8).match, true);
    expect_eq("named complex pair field pass",
              compare("{\"z\":[3,4]}", answer("", "[\"z = 3+4*i\"]"),
                      "named_values", 1e-8, 1e-8).match, true);

    // Structured JSON objects: recursive partial-key matching and unordered markers.
    expect_eq("structured object exact matches fields object",
              compare("{\"is_prime\":true,\"legendre\":{\"value\":1}}",
                      "{\"fields\":{\"is_prime\":true,\"legendre\":1,\"extra\":7},\"solution\":\"ok\"}",
                      "exact", 0.0, 0.0).match, true);
    expect_eq("structured object exact rejects wrong nested value",
              compare("{\"legendre\":1}",
                      "{\"fields\":{\"legendre\":-1}}",
                      "exact", 0.0, 0.0).match, false);
    expect_eq("structured object exact allows partial expected keys",
              compare("{\"factorization\":{\"factors\":[{\"p\":2,\"e\":3}]}}",
                      "{\"fields\":{\"factorization\":{\"factors\":[{\"p\":2,\"e\":3}],\"unit\":1}}}",
                      "exact", 0.0, 0.0).match, true);
    expect_eq("named_values supports nested structured objects",
              compare("{\"factorization\":{\"factors\":{\"__set__\":[{\"p\":3,\"e\":1},{\"p\":2,\"e\":3}]}}}",
                      "{\"fields\":{\"factorization\":{\"factors\":[{\"p\":2,\"e\":3},{\"p\":3,\"e\":1}]}}}",
                      "named_values", 1e-8, 1e-8).match, true);
    expect_eq("set marker ignores order",
              compare("{\"roots\":{\"__set__\":[1,2,3]}}",
                      "{\"fields\":{\"roots\":[3,1,2]}}",
                      "exact", 0.0, 0.0).match, true);
    expect_eq("set marker rejects missing element",
              compare("{\"roots\":{\"__set__\":[1,2,3]}}",
                      "{\"fields\":{\"roots\":[3,1,4]}}",
                      "exact", 0.0, 0.0).match, false);
    expect_eq("multiset marker preserves multiplicity",
              compare("{\"roots\":{\"__multiset__\":[1,1,2]}}",
                      "{\"fields\":{\"roots\":[2,1,1]}}",
                      "exact", 0.0, 0.0).match, true);
    expect_eq("multiset marker rejects wrong multiplicity",
              compare("{\"roots\":{\"__multiset__\":[1,1,2]}}",
                      "{\"fields\":{\"roots\":[2,1,3]}}",
                      "exact", 0.0, 0.0).match, false);
    expect_eq("multiset marker respects tolerance",
              compare("{\"values\":{\"__multiset__\":[1.0,2.0]}}",
                      "{\"fields\":{\"values\":[2.00000001,0.99999999]}}",
                      "named_values", 1e-6, 1e-6).match, true);
    expect_eq("exact structured object accepts top-level fields",
              compare("{\"x\":42,\"mod\":1001}",
                      "{\"fields\":{\"x\":42,\"mod\":1001}}",
                      "exact", 0.0, 0.0).match, true);

    // Discrete structured contract shapes (Phase 1.3).
    expect_eq("discrete combinatorics fields pass",
              compare("{\"binomial\":120,\"catalan\":42,\"is_prime\":true}",
                      "{\"fields\":{\"binomial\":120,\"catalan\":42,\"is_prime\":true,\"extra\":9}}",
                      "fields", 0.0, 0.0).match, true);
    expect_eq("discrete combinatorics wrong value",
              compare("{\"binomial\":120}", "{\"fields\":{\"binomial\":119}}",
                      "fields", 0.0, 0.0).match, false);
    expect_eq("discrete graph unreachable null distance pass",
              compare("{\"reachable\":false,\"distance\":null,\"path\":[]}",
                      "{\"fields\":{\"reachable\":false,\"distance\":null,\"path\":[]}}",
                      "fields", 0.0, 0.0).match, true);
    expect_eq("discrete graph reachable rejects null distance",
              compare("{\"reachable\":true,\"distance\":5,\"path\":[0,2,3]}",
                      "{\"fields\":{\"reachable\":true,\"distance\":null,\"path\":[0,2,3]}}",
                      "fields", 0.0, 0.0).match, false);
    expect_eq("discrete graph path order is significant",
              compare("{\"path\":[0,2,3]}",
                      "{\"fields\":{\"path\":[0,3,2]}}",
                      "fields", 0.0, 0.0).match, false);
    expect_eq("discrete relation structured pass",
              compare("{\"reflexive\":true,\"equivalence\":true,"
                      "\"classification\":\"equivalence relation\",\"closure\":[[1,1],[1,1]]}",
                      "{\"fields\":{\"reflexive\":true,\"equivalence\":true,"
                      "\"classification\":\"equivalence relation\",\"closure\":[[1,1],[1,1]]}}",
                      "fields", 0.0, 0.0).match, true);
    expect_eq("discrete relation closure wrong",
              compare("{\"closure\":[[1,1],[1,1]]}",
                      "{\"fields\":{\"closure\":[[1,0],[1,1]]}}",
                      "fields", 0.0, 0.0).match, false);
    expect_eq("discrete set output pass",
              compare("{\"result\":[1,2,3],\"power_set_size\":8}",
                      "{\"fields\":{\"result\":[1,2,3],\"power_set_size\":8}}",
                      "fields", 0.0, 0.0).match, true);
    expect_eq("discrete spanning tree count wrong",
              compare("{\"spanning_trees\":8}",
                      "{\"fields\":{\"spanning_trees\":9}}",
                      "fields", 0.0, 0.0).match, false);
    expect_eq("discrete malformed answer rejected",
              compare("{\"binomial\":120}", "{not json",
                      "fields", 0.0, 0.0).match, false);

    // Complex analysis structured contracts and local oracle validation (Phase 1.4).
    expect_eq("manifest complex arithmetic supported",
              manifest.resolve("ComplexAnalysis.Arithmetic", 0).supported(), true);
    expect_eq("manifest complex mobius supported",
              manifest.resolve("ComplexAnalysis.MobiusTransformations", 0).supported(), true);
    expect_eq("manifest complex polynomial roots supported",
              manifest.resolve("ComplexAnalysis.PolynomialRoots", 0).supported(), true);
    expect_eq("manifest complex legacy fixture still not exposed",
              manifest.resolve("ComplexGeometry.RootsOfUnity", 0).state ==
                  capability_manifest::State::NotExposed, true);
    expect_eq("complex arithmetic pair field pass",
              compare(R"({"value":[5,1]})",
                      R"({"fields":{"value":[5.0000001,1.0000001],"extra":7}})",
                      "fields", 1e-6, 1e-6).match, true);
    expect_eq("complex arithmetic pair wrong imaginary",
              compare(R"({"value":[5,1]})",
                      R"({"fields":{"value":[5,2]}})",
                      "fields", 1e-6, 1e-6).match, false);
    expect_eq("complex modulus and argument pass",
              compare(R"({"modulus":5,"argument":0.927295218})",
                      R"({"fields":{"modulus":5.0000001,"argument":0.9272953}})",
                      "fields", 1e-5, 1e-5).match, true);
    expect_eq("complex modulus wrong",
              compare(R"({"modulus":5})",
                      R"({"fields":{"modulus":4.9}})",
                      "fields", 1e-6, 1e-6).match, false);
    expect_eq("complex polynomial root multiset pass",
              compare(R"({"root_set":{"__multiset__":[[0,1],[0,-1]]}})",
                      R"({"fields":{"root_set":[[0,-1],[0,1]]}})",
                      "fields", 1e-6, 1e-6).match, true);
    expect_eq("complex polynomial root multiset wrong multiplicity",
              compare(R"({"root_set":{"__multiset__":[[0,1],[0,1]]}})",
                      R"({"fields":{"root_set":[[0,1],[0,-1]]}})",
                      "fields", 1e-6, 1e-6).match, false);
    expect_eq("complex Mobius nested fields pass",
              compare(R"({"determinant":[-1,0],"images":[[0,1],[1,0]],"cross_ratio_before":[1,0],"cross_ratio_after":[1,0],"fixed_points":{"__multiset__":[[1,0],[-1,0]]}})",
                      R"({"fields":{"determinant":[-1,0],"images":[[0,1],[1,0]],"cross_ratio_before":[1,0],"cross_ratio_after":[1,0],"fixed_points":[[-1,0],[1,0]]}})",
                      "fields", 1e-6, 1e-6).match, true);
    expect_eq("complex Mobius wrong image rejected",
              compare(R"({"images":[[0,1],[1,0]]})",
                      R"({"fields":{"images":[[0,2],[1,0]]}})",
                      "fields", 1e-6, 1e-6).match, false);
    expect_eq("complex malformed answer rejected",
              compare(R"({"value":[5,1]})", "{not json",
                      "fields", 1e-6, 1e-6).match, false);

    {
        using cpx::validate_complex_oracle;
        auto pass_ok = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                return !validate_complex_oracle(op, params, expected).empty();
            } catch (...) {
                return false;
            }
        };
        auto rejects = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                (void)validate_complex_oracle(op, params, expected);
                return false;
            } catch (const harness::ValidationError&) {
                return true;
            } catch (...) {
                return false;
            }
        };
        expect_eq("complex oracle arithmetic pass",
                  pass_ok("complex.arithmetic",
                          {{"case", "evaluate"},
                           {"expression", "(2 + 3*i)*(1 - i)"}},
                          R"({"value":[5,1]})"), true);
        expect_eq("complex oracle arithmetic wrong rejected",
                  rejects("complex.arithmetic",
                          {{"case", "evaluate"},
                           {"expression", "(2 + 3*i)*(1 - i)"}},
                          R"({"value":[5,2]})"), true);
        expect_eq("complex oracle malformed expected rejected",
                  rejects("complex.arithmetic",
                          {{"case", "evaluate"},
                           {"expression", "(2 + 3*i)*(1 - i)"}},
                          "{not json"), true);
        expect_eq("complex oracle polynomial roots pass",
                  pass_ok("complex.roots",
                          {{"case", "polynomial_roots"},
                           {"coefficients", {{1.0, 0.0}, {0.0, 0.0}, {1.0, 0.0}}}},
                          R"({"root_set":{"__multiset__":[[0,1],[0,-1]]}})"), true);
        expect_eq("complex oracle polynomial roots wrong rejected",
                  rejects("complex.roots",
                          {{"case", "polynomial_roots"},
                           {"coefficients", {{1.0, 0.0}, {0.0, 0.0}, {1.0, 0.0}}}},
                          R"({"root_set":{"__multiset__":[[0,1],[0,2]]}})"), true);
        expect_eq("complex oracle Laurent coefficients pass",
                  pass_ok("complex.laurent",
                          {{"case", "laurent"}, {"f", "exp(z)/z^3"},
                           {"min_power", -3}, {"max_power", 1}},
                          R"({"coefficients":[[1,0],[1,0],[0.5,0],[0.1666666667,0],[0.0416666667,0]]})"), true);
        expect_eq("complex oracle Laurent coefficients wrong rejected",
                  rejects("complex.laurent",
                          {{"case", "laurent"}, {"f", "exp(z)/z^3"},
                           {"min_power", -3}, {"max_power", 1}},
                          R"({"coefficients":[[1,0],[1,0],[0.5,0],[0.2,0],[0.0416666667,0]]})"), true);
    }

}

int main() {
    test_unit_core();
    test_unit_extended();
    std::cout << "Unit checks: " << checks - failures << "/" << checks << " passed\n";
    return failures ? 1 : 0;
}
