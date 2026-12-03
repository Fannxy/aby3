#include "plain_match.h"
#include "plainLib.cpp"
#include <chrono>

namespace hybrid_public_bench {
namespace {
using Clock = std::chrono::steady_clock;

double elapsed_ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

ColTable keys_to_coltable(const std::vector<int64_t>& keys) {
    ColTable table(1);
    table[0].reserve(keys.size());
    for (int64_t v : keys) table[0].emplace_back(v);
    return table;
}

std::vector<int64_t> coltable_to_indices(const ColTable& table) {
    std::vector<int64_t> out;
    if (table.empty()) return out;
    out.reserve(table[0].size());
    for (const auto& cell : table[0]) out.push_back(std::get<int64_t>(cell));
    return out;
}
} // namespace

PlainMatchResult run_plain_join(const std::vector<int64_t>& left_keys,
                                const std::vector<int64_t>& right_keys) {
    PlainMatchResult res;
    auto t0 = Clock::now();
    ColTable left_open = keys_to_coltable(left_keys);
    ColTable right_open = keys_to_coltable(right_keys);
    res.convert_in_ms = elapsed_ms(t0);

    // Exact operator sequence emitted by ExpandComposite + PlainCodeGen for LocalJoin.
    auto t1 = Clock::now();
    auto left_indexed = index(left_open);
    auto right_indexed = index(right_open);
    auto matched = join(left_indexed, right_indexed, {1}, {1}, {1, 0, 2});
    auto right_idx_tbl = project(matched, {2});
    auto left_idx_tbl = project(matched, {1});
    res.match_ms = elapsed_ms(t1);

    auto t2 = Clock::now();
    res.left_indices = coltable_to_indices(left_idx_tbl);
    res.right_indices = coltable_to_indices(right_idx_tbl);
    res.convert_out_ms = elapsed_ms(t2);
    return res;
}

PlainMatchResult run_plain_semijoin(const std::vector<int64_t>& left_keys,
                                    const std::vector<int64_t>& right_keys) {
    PlainMatchResult res;
    auto t0 = Clock::now();
    ColTable left_open = keys_to_coltable(left_keys);
    ColTable right_open = keys_to_coltable(right_keys);
    res.convert_in_ms = elapsed_ms(t0);

    // Exact operator sequence emitted by ExpandComposite + PlainCodeGen for LocalSemiJoin.
    auto t1 = Clock::now();
    auto left_indexed = index(left_open);
    auto right_indexed = index(right_open);
    auto matched = semi_join(left_indexed, right_indexed, {1}, {1}, {0, 1});
    auto left_idx_tbl = project(matched, {0});
    res.match_ms = elapsed_ms(t1);

    auto t2 = Clock::now();
    res.left_indices = coltable_to_indices(left_idx_tbl);
    res.convert_out_ms = elapsed_ms(t2);
    return res;
}

} // namespace hybrid_public_bench
