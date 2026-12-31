// SPDX-License-Identifier: GPL-3.0-or-later
// Public streaming verification report writer.
#include "report_internal.hpp"

namespace runner {
using namespace detail;

struct VerifyStream::Impl {
    EngineInfo info;
    VerifyStreamOptions opts;
    std::string engine;
    fs::path reports_dir;
    fs::path jsonl_path;
    fs::path csv_path;
    fs::path json_path;
    fs::path summary_path;
    fs::path md_path;
    std::ofstream jsonl;
    bool opened = false;
    bool finalized = false;
    std::unordered_set<std::string> completed_ids;
    VerifyCounts counts;
    int supported_passes = 0;
    std::vector<json> retained;

    Impl(EngineInfo i, VerifyStreamOptions o)
        : info(std::move(i)), opts(std::move(o)) {
        engine = info.id.empty() ? "engine" : info.id;
        reports_dir = fs::path(opts.report_dir) / "reports";
        jsonl_path = reports_dir / ("results." + engine + ".jsonl");
        csv_path = reports_dir / ("results." + engine + ".csv");
        json_path = reports_dir / ("results." + engine + ".json");
        summary_path = reports_dir / ("summary." + engine + ".json");
        md_path = reports_dir / ("VERIFICATION_REPORT." + engine + ".md");
    }

    void reset_counts() {
        counts = VerifyCounts();
        for (const auto& s : all_statuses()) counts.status_counts[s] = 0;
        supported_passes = 0;
    }

    void update_counts(const json& rec, bool accumulate_only = true) {
        (void)accumulate_only;
        const std::string status = rec_string(rec, "status");
        const std::string cap = rec_string(rec, "engine_capability_state");
        const std::string backend = rec_string(rec, "engine_backend");
        ++counts.total;
        counts.status_counts[status]++;
        counts.backend_counts[backend]++;
        harness::Status parsed_status;
        if (harness::status_from_name(status, parsed_status) &&
            harness::status_is_hard_failure(parsed_status))
            ++counts.hard_failures;
        if (cap.empty() || cap == "skipped") {
            ++counts.skipped;
        } else if (cap.rfind("NOT_", 0) == 0) {
            ++counts.unsupported;
        } else {
            ++counts.supported;
            if (status == "pass") ++supported_passes;
        }
        counts.coverage_percent = counts.total > 0
            ? 100.0 * counts.supported / counts.total : 0.0;
        counts.accuracy_on_supported_percent = counts.supported > 0
            ? 100.0 * supported_passes / counts.supported : 0.0;
    }
};

VerifyStream::VerifyStream(EngineInfo info, VerifyStreamOptions options)
    : impl_(std::make_unique<Impl>(std::move(info), std::move(options))) {}

VerifyStream::~VerifyStream() = default;

nlohmann::json result_record_json(const harness::TestResult& r) {
    json item = json::object();
    item["id"] = r.test ? r.test->id : "";
    item["domain"] = r.test ? r.test->domain : "";
    item["category"] = r.test ? r.test->category : "";
    item["difficulty"] = r.test ? r.test->difficulty : "";
    item["status"] = harness::status_name(r.status);
    item["elapsed_ms"] = r.elapsed_ms;
    item["oracle_ms"] = r.oracle_ms;
    item["engine_ms"] = r.engine_ms;
    item["ipc_ms"] = r.ipc_ms;
    item["output"] = r.output;
    item["error"] = r.error;
    item["operation"] = r.operation;
    item["engine_backend"] = r.engine_backend;
    item["engine_route"] = r.engine_route;
    item["engine_status"] = r.engine_status;
    item["engine_request"] = r.engine_request;
    item["engine_result"] = r.engine_result;
    item["engine_evidence"] = r.engine_evidence;
    item["engine_capability_state"] = r.engine_capability_state;
    item["engine_expected"] = r.engine_expected;
    item["engine_answer"] = r.engine_answer;
    item["engine_compare_kind"] = r.engine_compare_kind;
    item["engine_compare_detail"] = r.engine_compare_detail;
    item["engine_failure_kind"] = r.engine_failure_kind;
    item["oracle_source"] = r.oracle_source;
    if (r.test) {
        item["input"] = r.test->input;
        item["expected"] = r.test->expected;
        item["validation_method"] = r.test->validation_method;
    }
    return item;
}

void VerifyStream::open() {
    if (impl_->opened) return;
    impl_->reset_counts();
    impl_->completed_ids.clear();
    impl_->retained.clear();
    if (!impl_->opts.write_report) {
        impl_->opened = true;
        return;
    }
    std::error_code ec;
    fs::create_directories(impl_->reports_dir, ec);
    if (impl_->opts.resume && fs::exists(impl_->jsonl_path)) {
        repair_partial_trailing_line(impl_->jsonl_path);
        stream_jsonl(impl_->jsonl_path, [&](const json& rec, const std::string&) {
            const std::string id = rec_string(rec, "id");
            if (!id.empty()) impl_->completed_ids.insert(id);
            impl_->update_counts(rec);
        });
        impl_->jsonl.open(impl_->jsonl_path, std::ios::app);
    } else {
        impl_->jsonl.open(impl_->jsonl_path, std::ios::out | std::ios::trunc);
    }
    if (!impl_->jsonl) throw std::runtime_error("cannot open JSONL report " + impl_->jsonl_path.string());
    impl_->opened = true;
}

bool VerifyStream::completed(const std::string& id) const {
    return impl_->completed_ids.count(id) > 0;
}

void VerifyStream::add_result(const harness::TestResult& r) {
    add_result_json(result_record_json(r));
}

void VerifyStream::add_result_json(const nlohmann::json& record) {
    if (!impl_->opened) open();
    const std::string id = rec_string(record, "id");
    if (impl_->opts.resume && !id.empty() && impl_->completed_ids.count(id) > 0) {
        // Resume replay: already completed in an earlier run.
        return;
    }
    if (impl_->opts.write_report) {
        impl_->jsonl << record.dump() << "\n";
        impl_->jsonl.flush();
        if (!impl_->jsonl) throw std::runtime_error("failed while writing JSONL report");
    }
    if (!id.empty()) impl_->completed_ids.insert(id);
    impl_->update_counts(record);
    if (impl_->opts.keep_pass_payloads && rec_string(record, "status") == "pass")
        impl_->retained.push_back(record);
}

void VerifyStream::finalize() {
    if (!impl_->opened) open();
    if (!impl_->opts.write_report || impl_->finalized) return;
    impl_->jsonl.close();
    const Aggregates a = build_aggregates(impl_->jsonl_path);
    impl_->counts = a.counts;
    const json base = build_base_metadata(impl_->info, impl_->opts, a);

    // Final results JSON (streamed from the JSONL records).
    const fs::path json_tmp = impl_->json_path.string() + ".tmp";
    write_results_json_streaming(json_tmp, base, impl_->jsonl_path);
    replace_file(json_tmp, impl_->json_path);

    // Compact summary JSON.
    const fs::path summary_tmp = impl_->summary_path.string() + ".tmp";
    harness::write_text_atomic(summary_tmp.string(), base.dump(2) + "\n");
    replace_file(summary_tmp, impl_->summary_path);

    // Stream CSV directly from JSONL records.
    const fs::path csv_tmp = impl_->csv_path.string() + ".tmp";
    {
        std::ofstream os(csv_tmp, std::ios::binary | std::ios::trunc);
        if (!os) throw std::runtime_error("cannot open " + csv_tmp.string());
        os << "id,domain,category,difficulty,status,elapsed_ms,error,output,engine_backend,engine_route,engine_status,engine_request,engine_result,engine_evidence,engine_capability_state,engine_expected,engine_answer,engine_compare_kind,engine_compare_detail,engine_failure_kind\n";
        stream_jsonl(impl_->jsonl_path, [&](const json& rec, const std::string&) {
            std::ostringstream ms;
            ms << std::fixed << std::setprecision(4) << rec_double(rec, "elapsed_ms");
            os << csv_escape(rec_string(rec, "id")) << ","
               << csv_escape(rec_string(rec, "domain")) << ","
               << csv_escape(rec_string(rec, "category")) << ","
               << csv_escape(rec_string(rec, "difficulty")) << ","
               << csv_escape(rec_string(rec, "status")) << ","
               << ms.str() << ","
               << csv_escape(rec_string(rec, "error")) << ","
               << csv_escape(rec_string(rec, "output")) << ","
               << csv_escape(rec_string(rec, "engine_backend")) << ","
               << csv_escape(rec_string(rec, "engine_route")) << ","
               << csv_escape(rec_string(rec, "engine_status")) << ","
               << csv_escape(rec_string(rec, "engine_request")) << ","
               << csv_escape(rec_string(rec, "engine_result")) << ","
               << csv_escape(rec_string(rec, "engine_evidence")) << ","
               << csv_escape(rec_string(rec, "engine_capability_state")) << ","
               << csv_escape(rec_string(rec, "engine_expected")) << ","
               << csv_escape(rec_string(rec, "engine_answer")) << ","
               << csv_escape(rec_string(rec, "engine_compare_kind")) << ","
               << csv_escape(rec_string(rec, "engine_compare_detail")) << ","
               << csv_escape(rec_string(rec, "engine_failure_kind")) << "\n";
        });
        os.flush();
        if (!os) throw std::runtime_error("failed writing " + csv_tmp.string());
    }
    replace_file(csv_tmp, impl_->csv_path);

    // Markdown report streamed from JSONL (no full result array in RAM).
    const fs::path md_tmp = impl_->md_path.string() + ".tmp";
    write_markdown_streaming(md_tmp, impl_->info, impl_->opts, a, base);
    replace_file(md_tmp, impl_->md_path);

    if (impl_->opts.write_alias) {
        copy_file_atomic(impl_->json_path, impl_->reports_dir / "results.json");
        copy_file_atomic(impl_->csv_path, impl_->reports_dir / "results.csv");
        copy_file_atomic(impl_->md_path, impl_->reports_dir / "VERIFICATION_REPORT.md");
    }
    impl_->finalized = true;
}

const VerifyCounts& VerifyStream::counts() const {
    return impl_->counts;
}

std::string VerifyStream::jsonl_path() const {
    return impl_->jsonl_path.string();
}

std::string VerifyStream::report_json_path() const { return impl_->json_path.string(); }
std::string VerifyStream::report_csv_path() const { return impl_->csv_path.string(); }
std::string VerifyStream::report_md_path() const { return impl_->md_path.string(); }
std::string VerifyStream::summary_path() const { return impl_->summary_path.string(); }
const std::vector<nlohmann::json>& VerifyStream::retained_records() const {
    return impl_->retained;
}

void write_verify_reports(const EngineInfo& info,
                          const std::vector<harness::TestResult>& results,
                          const std::string& report_dir,
                          bool write_alias) {
    VerifyStreamOptions opts;
    opts.write_report = true;
    opts.write_alias = write_alias;
    opts.report_dir = report_dir;
    VerifyStream stream(info, opts);
    stream.open();
    for (const auto& r : results) stream.add_result(r);
    stream.finalize();
}

void write_verify_csv(const std::vector<harness::TestResult>& results,
                      const std::string& path) {
    std::ostringstream os;
    os << "id,domain,category,difficulty,status,elapsed_ms,error,output,engine_backend,engine_route,engine_status,engine_request,engine_result,engine_evidence,engine_capability_state,engine_expected,engine_answer,engine_compare_kind,engine_compare_detail,engine_failure_kind\n";
    for (const auto& r : results) {
        os << csv_escape(r.test ? r.test->id : "") << ","
           << csv_escape(r.test ? r.test->domain : "") << ","
           << csv_escape(r.test ? r.test->category : "") << ","
           << csv_escape(r.test ? r.test->difficulty : "") << ","
           << csv_escape(harness::status_name(r.status)) << ","
           << std::fixed << std::setprecision(4) << r.elapsed_ms << ","
           << csv_escape(r.error) << "," << csv_escape(r.output) << ","
           << csv_escape(r.engine_backend) << "," << csv_escape(r.engine_route) << ","
           << csv_escape(r.engine_status) << "," << csv_escape(r.engine_request) << ","
           << csv_escape(r.engine_result) << "," << csv_escape(r.engine_evidence) << ","
           << csv_escape(r.engine_capability_state) << "," << csv_escape(r.engine_expected) << ","
           << csv_escape(r.engine_answer) << "," << csv_escape(r.engine_compare_kind) << ","
           << csv_escape(r.engine_compare_detail) << "," << csv_escape(r.engine_failure_kind) << "\n";
    }
    harness::write_text_atomic(path, os.str());
}

} // namespace runner
