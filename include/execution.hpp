// SPDX-License-Identifier: GPL-3.0-or-later
// Engine construction, isolated worker execution, and resume-aware verify runs.
#pragma once

#include "runner.hpp"

#include <memory>
#include <string>
#include <vector>

namespace execution {

struct EngineHandle {
    runner::EngineInfo info;
    std::shared_ptr<engine::IMathEngine> engine;
    std::shared_ptr<void> holder;
};

// Construct the engine selected by CLI/config flags. For subprocess engines,
// performs the startup handshake and discovers version metadata.
bool create_engine(const harness::Config& cfg, EngineHandle& out, std::string& error);

// Hidden internal worker entrypoint used by run_verify().
int run_internal_worker(const harness::Config& cfg);

struct VerifyRunResult {
    runner::VerifyCounts counts;
    int executed = 0;
    int resumed_skipped = 0;
    bool interrupted = false;
    bool fatal = false;
    int exit_code = 0;
    std::string error;
};

// Execute selected verification cases in one or more isolated worker
// processes and stream results into the supplied VerifyStream.
VerifyRunResult run_verify(const runner::EngineInfo& info,
                           const std::vector<harness::CaseRef>& selected_cases,
                           const harness::Config& cfg,
                           int argc, char** argv,
                           runner::VerifyStream& stream);

} // namespace execution
