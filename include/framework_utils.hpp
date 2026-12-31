// SPDX-License-Identifier: GPL-3.0-or-later
// Utility helpers split from framework.hpp: RNG, statistics, JSON/report helpers.
#pragma once

#include "framework_core.hpp"

namespace harness {
// Streaming statistics accumulator with a bounded deterministic reservoir.
// Exact count/sum/min/max/mean are retained; percentiles/MAD/IQR are exact
// while the sample count fits in the reservoir and approximate afterwards.
class RunningStats {
public:
    static constexpr size_t kReservoirCap = 4096;

    void add(double v) {
        if (!has_value_) {
            min_value_ = max_value_ = v;
            has_value_ = true;
        } else {
            min_value_ = std::min(min_value_, v);
            max_value_ = std::max(max_value_, v);
        }
        sum_ += static_cast<long double>(v);
        ++count_;
        if (reservoir_.size() < kReservoirCap) {
            reservoir_.push_back(v);
        } else {
            const uint64_t r = next_rand();
            const size_t j = static_cast<size_t>(r % count_);
            if (j < kReservoirCap) reservoir_[j] = v;
        }
    }

    void merge(const RunningStats& other) {
        if (other.empty()) return;
        if (empty()) {
            *this = other;
            return;
        }
        if (!has_value_) {
            min_value_ = other.min_value_;
            max_value_ = other.max_value_;
            has_value_ = true;
        } else {
            min_value_ = std::min(min_value_, other.min_value_);
            max_value_ = std::max(max_value_, other.max_value_);
        }
        const size_t self_count = count_;
        const size_t other_count = other.count_;
        if (reservoir_.size() + other.reservoir_.size() <= kReservoirCap) {
            count_ += other_count;
            sum_ += other.sum_;
            reservoir_.insert(reservoir_.end(), other.reservoir_.begin(),
                              other.reservoir_.end());
            return;
        }
        // Weighted merge of two uniform reservoir samples. Each stored sample
        // represents count/sample_size observations; Efraimidis-Spirakis keys
        // preserve that weighting when reducing the combined pool to the cap.
        struct WeightedSample {
            double key;
            double value;
        };
        const auto uniform01 = [this]() {
            const double numerator =
                static_cast<double>(next_rand() >> 11) + 1.0;
            const double denominator =
                static_cast<double>((1ULL << 53)) + 1.0;
            return numerator / denominator;
        };
        std::vector<WeightedSample> pool;
        pool.reserve(reservoir_.size() + other.reservoir_.size());
        const double self_weight =
            static_cast<double>(self_count) /
            static_cast<double>(reservoir_.size());
        const double other_weight =
            static_cast<double>(other_count) /
            static_cast<double>(other.reservoir_.size());
        for (double v : reservoir_)
            pool.push_back({std::log(uniform01()) / self_weight, v});
        for (double v : other.reservoir_)
            pool.push_back({std::log(uniform01()) / other_weight, v});
        std::nth_element(pool.begin(), pool.begin() + kReservoirCap, pool.end(),
                         [](const WeightedSample& a, const WeightedSample& b) {
                             return a.key > b.key;
                         });
        pool.resize(kReservoirCap);
        reservoir_.clear();
        reservoir_.reserve(pool.size());
        for (const auto& sample : pool) reservoir_.push_back(sample.value);
        count_ += other_count;
        sum_ += other.sum_;
    }

    bool empty() const { return count_ == 0; }
    size_t count() const { return count_; }
    double mean() const {
        return count_ ? static_cast<double>(sum_ / static_cast<long double>(count_)) : 0.0;
    }
    double min_value() const { return has_value_ ? min_value_ : 0.0; }
    double max_value() const { return has_value_ ? max_value_ : 0.0; }
    double median() const { return percentile_of(reservoir_, 0.50); }
    double percentile(double p) const { return percentile_of(reservoir_, p); }
    double mad() const {
        if (reservoir_.empty()) return 0.0;
        const double med = median();
        std::vector<double> dev;
        dev.reserve(reservoir_.size());
        for (double x : reservoir_) dev.push_back(std::fabs(x - med));
        return median_of(std::move(dev));
    }
    double iqr() const {
        if (reservoir_.empty()) return 0.0;
        return percentile(0.75) - percentile(0.25);
    }
    const std::vector<double>& samples() const { return reservoir_; }

private:
    uint64_t next_rand() {
        static std::atomic<uint64_t> seq{0};
        if (rng_state_ == 0) {
            const uint64_t id = seq.fetch_add(1, std::memory_order_relaxed);
            rng_state_ = 0x9e3779b97f4a7c15ULL ^ (id * 0xbf58476d1ce4e5b9ULL);
            if (rng_state_ == 0) rng_state_ = 1;
        }
        rng_state_ ^= rng_state_ >> 12;
        rng_state_ ^= rng_state_ << 25;
        rng_state_ ^= rng_state_ >> 27;
        return rng_state_ * 2685821657736338717ULL;
    }

    size_t count_ = 0;
    long double sum_ = 0.0L;
    double min_value_ = 0.0;
    double max_value_ = 0.0;
    bool has_value_ = false;
    uint64_t rng_state_ = 0;
    std::vector<double> reservoir_;
};

inline std::string json_escape(const std::string& s) {
    std::ostringstream os;
    for (unsigned char c : s) {
        switch (c) {
        case '"': os << "\\\""; break;
        case '\\': os << "\\\\"; break;
        case '\n': os << "\\n"; break;
        case '\r': os << "\\r"; break;
        case '\t': os << "\\t"; break;
        default:
            if (c < 0x20) os << "\\u" << std::hex << std::setw(4) << std::setfill('0') << int(c) << std::dec;
            else os << static_cast<char>(c);
        }
    }
    return os.str();
}

inline std::string iso8601_utc_now() {
    auto now = std::chrono::system_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                  now.time_since_epoch()) % 1000;
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    std::ostringstream os;
    os << std::put_time(&tm, "%Y-%m-%dT%H:%M:%S") << '.'
       << std::setw(3) << std::setfill('0') << ms.count() << 'Z';
    return os.str();
}

inline std::string make_run_id() {
    auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                  std::chrono::system_clock::now().time_since_epoch())
                  .count();
    std::ostringstream os;
    os << std::hex << ns;
    return os.str();
}

inline void ensure_run_metadata() {
    if (config().generated_at.empty()) config().generated_at = iso8601_utc_now();
    if (config().run_id.empty()) config().run_id = make_run_id();
}

inline void write_text_atomic(const std::string& path, const std::string& content) {
    const std::string tmp = path + ".tmp";
    {
        std::ofstream os(tmp, std::ios::binary | std::ios::trunc);
        if (!os) throw std::runtime_error("Cannot open output temp file: " + tmp);
        os.write(content.data(), static_cast<std::streamsize>(content.size()));
        os.flush();
        if (!os) throw std::runtime_error("Failed while writing output temp file: " + tmp);
        os.close();
        if (os.fail()) throw std::runtime_error("Failed to close output temp file: " + tmp);
    }
#if defined(__unix__) || defined(__APPLE__)
    {
        const int fd = ::open(tmp.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) {
            const std::string msg = std::strerror(errno);
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
            throw std::runtime_error("Cannot open output temp file for sync " + tmp +
                                     ": " + msg);
        }
        if (::fsync(fd) != 0) {
            const std::string msg = std::strerror(errno);
            ::close(fd);
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
            throw std::runtime_error("Cannot sync output temp file " + tmp + ": " + msg);
        }
        if (::close(fd) != 0) {
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
            throw std::runtime_error("Cannot close output temp file " + tmp);
        }
    }
#endif
    std::error_code ec;
    std::filesystem::rename(tmp, path, ec);
    if (ec) {
        std::error_code ignored;
        std::filesystem::remove(tmp, ignored);
        throw std::runtime_error("Cannot replace output file " + path + ": " + ec.message());
    }
}

inline std::vector<std::string> split_csv_list(const std::string& s) {
    std::vector<std::string> out;
    std::string cur;
    for (char ch : s) {
        if (ch == ',') {
            if (!cur.empty()) out.push_back(cur);
            cur.clear();
        } else if (!std::isspace(static_cast<unsigned char>(ch))) {
            cur.push_back(ch);
        }
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

inline bool valid_cost_class(const std::string& s) {
    return s == "micro" || s == "standard" || s == "heavy" || s == "stress";
}

inline std::vector<std::string> profile_cost_classes(const std::string& profile) {
    if (profile.empty() || profile == "full" || profile == "all" || profile == "default")
        return {"micro", "standard", "heavy", "stress"};
    if (profile == "fast" || profile == "ci" || profile == "light" ||
        profile == "standard")
        return {"micro", "standard"};
    if (profile == "heavy") return {"heavy", "stress"};
    if (profile == "stress") return {"stress"};
    if (profile == "micro") return {"micro"};
    return {};
}

inline std::vector<std::string> effective_cost_classes(const Config& c) {
    std::vector<std::string> allowed = profile_cost_classes(c.profile);
    if (!c.cost_class.empty()) {
        auto requested = split_csv_list(c.cost_class);
        std::vector<std::string> filtered;
        for (const auto& r : requested) {
            if (std::find(allowed.begin(), allowed.end(), r) != allowed.end())
                filtered.push_back(r);
        }
        allowed = std::move(filtered);
    }
    return allowed;
}

inline bool matches_metadata(const std::string& id, const std::string& domain,
                             const std::string& category, const std::string& description,
                             const std::string& cost_class, const Config& c) {
    if (!c.selector_domain.empty() && domain != c.selector_domain) return false;
    if (!c.selector_category.empty()) {
        if (category != c.selector_category &&
            category.rfind(c.selector_category, 0) != 0) return false;
    }
    if (!c.selector_test.empty() && id != c.selector_test) return false;
    if (!c.filter.empty()) {
        const std::string haystack = id + " " + domain + " " + category + " " + description;
        try {
            std::regex re(c.filter);
            if (!std::regex_search(haystack, re)) return false;
        } catch (const std::regex_error&) {
            if (haystack.find(c.filter) == std::string::npos) return false;
        }
    }
    if (!c.profile.empty() || !c.cost_class.empty()) {
        auto allowed = effective_cost_classes(c);
        if (std::find(allowed.begin(), allowed.end(), cost_class) == allowed.end())
            return false;
    }
    return true;
}

inline bool matches(const TestCase& tc, const Config& c) {
    return matches_metadata(tc.id, tc.domain, tc.category, tc.description, tc.cost_class, c);
}

inline bool matches_ref(const CaseRef& ref, const Config& c) {
    if (!ref.valid()) return false;
    if (!c.selector_domain.empty() && ref.domain() != c.selector_domain) return false;
    if (!c.selector_test.empty() && ref.id != c.selector_test) return false;
    const bool need_header = !c.selector_category.empty() || !c.filter.empty() ||
                             !c.profile.empty() || !c.cost_class.empty();
    if (!need_header) return true;
    const TestHeader h = ref.header();
    return matches_metadata(h.id, h.domain, h.category, h.description, h.cost_class, c);
}

inline void validate_registry() {
    const auto& reg = Registry::instance();
    std::regex id_re("^[A-Z][A-Z0-9_]*-[0-9]+$");
    if (!reg.families().empty()) {
        std::regex prefix_re("^[A-Z][A-Z0-9_]*$");
        // Lazy families share the format PREFIX-NNNN. Validate each family's
        // numeric interval at the family level and reject overlapping
        // intervals per prefix instead of expanding every test ID.
        std::map<std::string, std::vector<std::pair<int64_t, int64_t>>> intervals;
        for (const auto& fam : reg.families()) {
            if (fam.domain.empty()) throw std::runtime_error("Lazy family has empty domain");
            if (fam.count <= 0) throw std::runtime_error("Lazy family has non-positive count");
            if (fam.id_prefix.empty()) throw std::runtime_error("Lazy family has empty ID prefix");
            if (!std::regex_match(fam.id_prefix, prefix_re))
                throw std::runtime_error("Malformed test ID prefix: " + fam.id_prefix);
            if (fam.first_number <= 0)
                throw std::runtime_error("Lazy family has invalid first_number: " +
                                         std::to_string(fam.first_number));
            const int64_t first = fam.first_number;
            const int64_t last = first + static_cast<int64_t>(fam.count);
            auto& ranges = intervals[fam.id_prefix];
            for (const auto& existing : ranges) {
                if (first < existing.second && existing.first < last) {
                    throw std::runtime_error("Duplicate test ID range for prefix " +
                                             fam.id_prefix + ": " + fam.id_for(0));
                }
            }
            ranges.emplace_back(first, last);
        }
        return;
    }
    std::set<std::string> ids;
    const auto& cases = reg.cases();
    for (const auto& tc : cases) {
        if (tc.id.empty()) throw std::runtime_error("Empty test ID");
        if (!ids.insert(tc.id).second)
            throw std::runtime_error("Duplicate test ID: " + tc.id);
        if (!std::regex_match(tc.id, id_re))
            throw std::runtime_error("Malformed test ID: " + tc.id);
        if (tc.domain.empty()) throw std::runtime_error("Test " + tc.id + " has empty domain");
        if (tc.category.empty()) throw std::runtime_error("Test " + tc.id + " has empty category");
        if (tc.description.empty()) throw std::runtime_error("Test " + tc.id + " has empty description");
        if (tc.validation_method.empty())
            throw std::runtime_error("Test " + tc.id + " has empty validation method");
    }
}

inline std::string dataset_file_for_domain(const std::string& domain) {
    if (domain == "algebra") return "algebra_tests.json";
    if (domain == "ode") return "ode_tests.json";
    if (domain == "geometry") return "geometry_tests.json";
    if (domain == "linear_algebra") return "linear_algebra_tests.json";
    if (domain == "calculus") return "calculus_tests.json";
    if (domain == "statistics") return "statistics_tests.json";
    if (domain == "multivariable_calculus") return "multivariable_calculus_tests.json";
    if (domain == "discrete") return "discrete_tests.json";
    if (domain == "complex_analysis") return "complex_analysis_tests.json";
    if (domain == "pde") return "pde_tests.json";
    if (domain == "numerical") return "numerical_tests.json";
    if (domain == "adversarial") return "adversarial_tests.json";
    std::string safe;
    for (unsigned char ch : domain) {
        if (std::isalnum(ch)) safe.push_back(static_cast<char>(std::tolower(ch)));
        else if (!safe.empty() && safe.back() != '_') safe.push_back('_');
    }
    while (!safe.empty() && safe.back() == '_') safe.pop_back();
    if (safe.empty()) safe = "domain";
    std::ostringstream suffix;
    suffix << std::hex << (hash_string(domain) & 0xffffffffULL);
    return safe + "_" + suffix.str() + "_tests.json";
}

inline void write_datasets(const std::string& dir) {
    ensure_run_metadata();
    const auto& reg = Registry::instance();
    std::vector<std::string> domains;
    std::set<std::string> seen_domains;
    auto add_domain = [&](const std::string& domain) {
        if (seen_domains.insert(domain).second) domains.push_back(domain);
    };
    if (!reg.families().empty()) {
        for (const auto& fam : reg.families()) add_domain(fam.domain);
        for (const auto& domain : domains) {
            int count = 0;
            for (const auto& fam : reg.families())
                if (fam.domain == domain) count += fam.count;
            const std::string file = dataset_file_for_domain(domain);
            const std::string path = dir + "/" + file;
            std::ostringstream os;
            os << "{\n";
            os << "  \"generated_at\": \"" << json_escape(config().generated_at) << "\",\n";
            os << "  \"run_id\": \"" << json_escape(config().run_id) << "\",\n";
            os << "  \"domain\": \"" << json_escape(domain) << "\",\n";
            os << "  \"count\": " << count << ",\n";
            os << "  \"tests\": [\n";
            bool first = true;
            for (const auto& fam : reg.families()) {
                if (fam.domain != domain) continue;
                for (int i = 0; i < fam.count; ++i) {
                    TestCase tc = CaseRef{&fam, i, fam.id_for(i)}.materialize();
                    if (!first) os << ",\n";
                    first = false;
                    os << "    {\n";
                    os << "      \"id\": \"" << json_escape(tc.id) << "\",\n";
                    os << "      \"domain\": \"" << json_escape(tc.domain) << "\",\n";
                    os << "      \"category\": \"" << json_escape(tc.category) << "\",\n";
                    os << "      \"difficulty\": \"" << json_escape(tc.difficulty) << "\",\n";
                    os << "      \"description\": \"" << json_escape(tc.description) << "\",\n";
                    os << "      \"input\": \"" << json_escape(tc.input) << "\",\n";
                    os << "      \"expected\": \"" << json_escape(tc.expected) << "\",\n";
                    os << "      \"validation\": \"" << json_escape(tc.validation_method) << "\"\n";
                    os << "    }";
                }
            }
            os << "\n  ]\n}\n";
            write_text_atomic(path, os.str());
        }
        return;
    }
    const auto& cases = reg.cases();
    for (const auto& tc : cases) add_domain(tc.domain);
    for (const auto& domain : domains) {
        int count = 0;
        for (const auto& tc : cases) if (tc.domain == domain) ++count;
        const std::string file = dataset_file_for_domain(domain);
        const std::string path = dir + "/" + file;
        std::ostringstream os;
        os << "{\n";
        os << "  \"generated_at\": \"" << json_escape(config().generated_at) << "\",\n";
        os << "  \"run_id\": \"" << json_escape(config().run_id) << "\",\n";
        os << "  \"domain\": \"" << json_escape(domain) << "\",\n";
        os << "  \"count\": " << count << ",\n";
        os << "  \"tests\": [\n";
        bool first = true;
        for (const auto& tc : cases) {
            if (tc.domain != domain) continue;
            if (!first) os << ",\n";
            first = false;
            os << "    {\n";
            os << "      \"id\": \"" << json_escape(tc.id) << "\",\n";
            os << "      \"domain\": \"" << json_escape(tc.domain) << "\",\n";
            os << "      \"category\": \"" << json_escape(tc.category) << "\",\n";
            os << "      \"difficulty\": \"" << json_escape(tc.difficulty) << "\",\n";
            os << "      \"description\": \"" << json_escape(tc.description) << "\",\n";
            os << "      \"input\": \"" << json_escape(tc.input) << "\",\n";
            os << "      \"expected\": \"" << json_escape(tc.expected) << "\",\n";
            os << "      \"validation\": \"" << json_escape(tc.validation_method) << "\"\n";
            os << "    }";
        }
        os << "\n  ]\n}\n";
        write_text_atomic(path, os.str());
    }
}

} // namespace harness
