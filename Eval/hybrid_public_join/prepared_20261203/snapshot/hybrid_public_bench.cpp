// Microbenchmark for PublicJoin, PublicSemiJoin, HybridJoin, and HybridSemiJoin
// strictly following pii_feddb/src/physical/ExpandComposite.cpp and reusing
// feddb_runtime.h (ABY3 mixed-column runtime) + plainLib.cpp (local matching).
#include "feddb_runtime.h"
#include "plain_match.h"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

using namespace aby3;
using namespace oc;
using Clock = std::chrono::steady_clock;

namespace {

double elapsed_ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

void barrier(Sh3Runtime& rt) {
    int token = 1, received = 0;
    rt.mComm.mNext.asyncSendCopy(token);
    rt.mComm.mPrev.recv(received);
    rt.mComm.mPrev.asyncSendCopy(token);
    rt.mComm.mNext.recv(received);
}

i64Matrix read_csv(const std::string& path, size_t rows, size_t cols) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot read " + path);
    i64Matrix data(rows, cols);
    std::string line;
    size_t row = 0;
    while (std::getline(in, line)) {
        if (row >= rows) throw std::runtime_error("Too many CSV rows");
        std::istringstream stream(line);
        for (size_t col = 0; col < cols; ++col) {
            i64 value;
            if (!(stream >> value)) throw std::runtime_error("Invalid integer CSV");
            data(row, col) = value;
            if (col + 1 < cols) {
                char comma;
                if (!(stream >> comma) || comma != ',')
                    throw std::runtime_error("Missing CSV comma");
            }
        }
        stream >> std::ws;
        if (!stream.eof()) throw std::runtime_error("Extra CSV columns");
        ++row;
    }
    if (row != rows) throw std::runtime_error("CSV row count mismatch");
    return data;
}

struct RepMetrics {
    int rep = 0;
    size_t observed_M = 0;
    double shuffle_left_ms = 0.0;
    double shuffle_right_ms = 0.0;
    double open_keys_ms = 0.0;
    double phase1_mpc_ms = 0.0;
    double local_match_ms = 0.0;
    double local_convert_ms = 0.0;
    double wait_local_ms = 0.0;
    double broadcast_shape_ms = 0.0;
    double close_idx_ms = 0.0;
    double recover_left_ms = 0.0;
    double recover_right_ms = 0.0;
    double output_shuffle_ms = 0.0;
    double phase3_mpc_ms = 0.0;
    double mpc_compute_ms = 0.0;
    double total_op_ms = 0.0;
};

feddb_codegen::Mixed run_shuffle(int role, const feddb_codegen::Mixed& input,
                                 Sh3Encryptor& enc, Sh3Evaluator& eval, Sh3Runtime& rt) {
    auto shared_in = feddb_codegen::share_all(role, input, enc, eval, rt);
    feddb_codegen::Shared shared_out = shared_in;
    if (!shared_in.empty() && shared_in[0].rows() != 0) {
        shuffle(role, shared_in, shared_out, enc, eval, rt);
    }
    return feddb_codegen::mixed(shared_out);
}

feddb_codegen::Mixed run_oblivious_index(int role, const feddb_codegen::Mixed& payload_mixed,
                                         const feddb_codegen::Mixed& idx_mixed,
                                         Sh3Encryptor& enc, Sh3Evaluator& eval, Sh3Runtime& rt) {
    auto payload = feddb_codegen::share_all(role, payload_mixed, enc, eval, rt);
    auto indices = feddb_codegen::as_shared(role, idx_mixed[0], enc, eval, rt);
    feddb_codegen::Shared output(payload.size());
    if (indices.rows() == 0) {
        for (auto& col : output) col.resize(0, 1);
    } else {
        oblivious_idx_select(role, payload, indices, output, enc, eval, rt);
    }
    return feddb_codegen::mixed(output);
}

} // namespace

int main(int argc, char** argv) {
    try {
        CLP cmd(argc, argv);
        const int role = cmd.get<int>("role");
        if (role < 0 || role > 2) throw std::runtime_error("role must be 0..2");

        const std::string op = cmd.get<std::string>("op");
        const bool is_public = (op == "public_join" || op == "public_semijoin");
        const bool is_hybrid = (op == "hybrid_join" || op == "hybrid_semijoin");
        const bool is_semi = (op == "public_semijoin" || op == "hybrid_semijoin");
        if (!is_public && !is_hybrid) {
            throw std::runtime_error(
                "op must be public_join, public_semijoin, hybrid_join, or hybrid_semijoin");
        }
        const int repeats = cmd.isSet("repeats") ? cmd.get<int>("repeats") : (is_public ? 5 : 1);
        if (repeats < 1) throw std::runtime_error("repeats must be >= 1");

        size_t nl = 0, nr = 0, cl = 0, cr = 0, expected_semi = 0, expected_join = 0;
        std::ifstream meta(cmd.get<std::string>("metadata"));
        if (!(meta >> nl >> nr >> cl >> cr >> expected_semi >> expected_join)) {
            throw std::runtime_error("Invalid metadata");
        }
        if (!nl || !nr || cl != 2 || cr != 3) {
            throw std::runtime_error("Expected q0 (1,2) schema with left_cols=2, right_cols=3");
        }
        const size_t expected_M = is_semi ? expected_semi : expected_join;
        const size_t expected_cols = is_semi ? cl : (cl + cr - 1);

        auto start = Clock::now();
        i64Matrix left_plain, right_plain;
        if (role == 0) left_plain = read_csv(cmd.get<std::string>("left"), nl, cl);
        if (role == 1) right_plain = read_csv(cmd.get<std::string>("right"), nr, cr);
        const double read_ms = elapsed_ms(start);

        if (cmd.isSet("check-input-only")) {
            std::cout << "[INPUT_OK] role=" << role << " op=" << op << "\n";
            return 0;
        }

        IOService ios;
        Sh3Encryptor enc;
        Sh3Evaluator eval;
        Sh3Runtime rt;

        start = Clock::now();
        basic_setup(role, ios, enc, eval, rt);
        const double setup_ms = elapsed_ms(start);

        start = Clock::now();
        auto share_table = [&](const i64Matrix& table, size_t rows, size_t cols, int owner) {
            feddb_codegen::Mixed result;
            result.reserve(cols);
            for (size_t c = 0; c < cols; ++c) {
                si64Matrix col_share(rows, 1);
                if (role == owner) {
                    i64Matrix col_plain = table.col(c);
                    enc.localIntMatrix(rt, col_plain, col_share).get();
                } else {
                    enc.remoteIntMatrix(rt, col_share).get();
                }
                result.emplace_back(std::move(col_share));
            }
            return result;
        };
        const feddb_codegen::Mixed left_base = share_table(left_plain, nl, cl, 0);
        const feddb_codegen::Mixed right_base = share_table(right_plain, nr, cr, 1);
        left_plain.resize(0, 0);
        right_plain.resize(0, 0);
        const double share_ms = elapsed_ms(start);

        std::vector<RepMetrics> reps;
        reps.reserve(repeats);
        feddb_codegen::Mixed final_output;

        for (int rep = 0; rep < repeats; ++rep) {
            // Prepare fresh input handles outside the timed window.
            feddb_codegen::Mixed left_in = left_base;
            feddb_codegen::Mixed right_in = right_base;
            RepMetrics m;
            m.rep = rep;

            barrier(rt);
            const auto t_op_start = Clock::now();

            // ==================== Phase 1: MPC (indexed_keys) ====================
            // Strictly follows ExpandComposite.cpp:32-47.
            feddb_codegen::Mixed left_payload;
            feddb_codegen::Mixed right_payload;
            if (is_hybrid) {
                auto t0 = Clock::now();
                left_payload = run_shuffle(role, left_in, enc, eval, rt);
                m.shuffle_left_ms = elapsed_ms(t0);

                // ExpandComposite.cpp:99 shuffles full right input (all 3 cols)
                // for both HybridJoin and HybridSemiJoin.
                t0 = Clock::now();
                right_payload = run_shuffle(role, right_in, enc, eval, rt);
                m.shuffle_right_ms = elapsed_ms(t0);
            } else {
                left_payload = std::move(left_in);
                right_payload = std::move(right_in);
            }

            auto t_open = Clock::now();
            feddb_codegen::Mixed left_key_col = {left_payload[0]};
            feddb_codegen::Mixed right_key_col = {right_payload[0]};
            feddb_codegen::Plain opened_left =
                feddb_codegen::open_mixed(role, 0, left_key_col, enc, rt);
            feddb_codegen::Plain opened_right =
                feddb_codegen::open_mixed(role, 0, right_key_col, enc, rt);
            m.open_keys_ms = elapsed_ms(t_open);
            m.phase1_mpc_ms = elapsed_ms(t_op_start);

            // ==================== Phase 2: Local Match (role 0) ====================
            // Strictly follows ExpandComposite.cpp:43-46, 100-111 + PlainCodeGen.
            i64Matrix shape(1, 1);
            shape(0, 0) = 0;
            feddb_codegen::Plain idx_L(1);
            feddb_codegen::Plain idx_R(1);
            Clock::time_point t_p3_start;

            if (role == 0) {
                auto t_c0 = Clock::now();
                std::vector<int64_t> lkeys(nl), rkeys(nr);
                for (size_t i = 0; i < nl; ++i) lkeys[i] = opened_left[0](i, 0);
                for (size_t i = 0; i < nr; ++i) rkeys[i] = opened_right[0](i, 0);
                double extra_conv_ms = elapsed_ms(t_c0);

                hybrid_public_bench::PlainMatchResult match_res =
                    is_semi ? hybrid_public_bench::run_plain_semijoin(lkeys, rkeys)
                            : hybrid_public_bench::run_plain_join(lkeys, rkeys);

                auto t_c1 = Clock::now();
                const size_t matched_rows = match_res.left_indices.size();
                idx_L[0].resize(matched_rows, 1);
                for (size_t i = 0; i < matched_rows; ++i) {
                    idx_L[0](i, 0) = match_res.left_indices[i];
                }
                if (!is_semi) {
                    idx_R[0].resize(matched_rows, 1);
                    for (size_t i = 0; i < matched_rows; ++i) {
                        idx_R[0](i, 0) = match_res.right_indices[i];
                    }
                }
                extra_conv_ms += elapsed_ms(t_c1);

                m.local_match_ms = match_res.match_ms;
                m.local_convert_ms =
                    match_res.convert_in_ms + match_res.convert_out_ms + extra_conv_ms;

                shape(0, 0) = static_cast<i64>(matched_rows);
                t_p3_start = Clock::now();
                auto t_b = Clock::now();
                feddb_codegen::broadcast(role, 0, shape, rt);
                m.broadcast_shape_ms = elapsed_ms(t_b);
            } else {
                auto t_wait = Clock::now();
                feddb_codegen::broadcast(role, 0, shape, rt);
                t_p3_start = Clock::now();
                m.wait_local_ms = elapsed_ms(t_wait);

                const size_t matched_rows = static_cast<size_t>(shape(0, 0));
                idx_L[0].resize(matched_rows, 1);
                if (!is_semi) idx_R[0].resize(matched_rows, 1);
            }

            // ==================== Phase 3: MPC (recover_payload + output) ====================
            // Strictly follows ExpandComposite.cpp:49-65, 113-133.
            feddb_codegen::Mixed rep_output;
            if (is_public) {
                auto t0 = Clock::now();
                auto left_rec =
                    feddb_codegen::mixed_public_gather(role, 0, idx_L, left_payload, rt);
                m.recover_left_ms = elapsed_ms(t0);

                if (is_semi) {
                    rep_output = {left_rec[0], left_rec[1]};
                } else {
                    t0 = Clock::now();
                    auto right_rec =
                        feddb_codegen::mixed_public_gather(role, 0, idx_R, right_payload, rt);
                    m.recover_right_ms = elapsed_ms(t0);

                    // concat_cols + project merged-key layout: (key, left_other, right_other_1, right_other_2)
                    rep_output = {left_rec[0], left_rec[1], right_rec[1], right_rec[2]};
                }
            } else {
                auto t0 = Clock::now();
                auto closed_L = feddb_codegen::close_mixed(role, 0, idx_L, {false}, enc, rt);
                feddb_codegen::Mixed closed_R;
                if (!is_semi) {
                    closed_R = feddb_codegen::close_mixed(role, 0, idx_R, {false}, enc, rt);
                }
                m.close_idx_ms = elapsed_ms(t0);

                t0 = Clock::now();
                auto left_rec =
                    run_oblivious_index(role, left_payload, closed_L, enc, eval, rt);
                m.recover_left_ms = elapsed_ms(t0);

                feddb_codegen::Mixed pre_shuffle;
                if (is_semi) {
                    pre_shuffle = {left_rec[0], left_rec[1]};
                } else {
                    t0 = Clock::now();
                    auto right_rec =
                        run_oblivious_index(role, right_payload, closed_R, enc, eval, rt);
                    m.recover_right_ms = elapsed_ms(t0);
                    pre_shuffle = {left_rec[0], left_rec[1], right_rec[1], right_rec[2]};
                }

                t0 = Clock::now();
                rep_output = run_shuffle(role, pre_shuffle, enc, eval, rt);
                m.output_shuffle_ms = elapsed_ms(t0);
            }

            m.phase3_mpc_ms = elapsed_ms(t_p3_start);
            m.total_op_ms = elapsed_ms(t_op_start);
            m.mpc_compute_ms = m.phase1_mpc_ms + m.phase3_mpc_ms;
            m.observed_M = rep_output.empty() ? 0 : static_cast<size_t>(feddb_codegen::rows(rep_output[0]));
            reps.push_back(m);
            if (rep == repeats - 1) final_output = std::move(rep_output);
        }

        const size_t n = final_output.empty() ? 0 : static_cast<size_t>(feddb_codegen::rows(final_output[0]));
        double reveal_ms = 0.0, write_ms = 0.0;
        bool revealed = false;

        auto write_metrics = [&]() {
            rusage usage{};
            getrusage(RUSAGE_SELF, &usage);
            std::ofstream out("metrics.json");
            out << std::fixed << std::setprecision(6);
            out << "{\n"
                << "  \"role\": " << role << ",\n"
                << "  \"op\": \"" << op << "\",\n"
                << "  \"repeats\": " << repeats << ",\n"
                << "  \"L\": " << nl << ",\n"
                << "  \"R\": " << nr << ",\n"
                << "  \"left_cols\": " << cl << ",\n"
                << "  \"right_cols\": " << cr << ",\n"
                << "  \"expected_M\": " << expected_M << ",\n"
                << "  \"expected_join_M\": " << expected_join << ",\n"
                << "  \"expected_semi_M\": " << expected_semi << ",\n"
                << "  \"observed_M\": " << n << ",\n"
                << "  \"output_cols\": " << final_output.size() << ",\n"
                << "  \"read_ms\": " << read_ms << ",\n"
                << "  \"setup_ms\": " << setup_ms << ",\n"
                << "  \"share_ms\": " << share_ms << ",\n"
                << "  \"reveal_ms\": " << reveal_ms << ",\n"
                << "  \"write_ms\": " << write_ms << ",\n"
                << "  \"max_rss_kib\": " << usage.ru_maxrss << ",\n"
                << "  \"revealed\": " << (revealed ? "true" : "false") << ",\n"
                << "  \"reps\": [\n";
            for (size_t i = 0; i < reps.size(); ++i) {
                const auto& r = reps[i];
                out << "    {"
                    << "\"rep\": " << r.rep
                    << ", \"observed_M\": " << r.observed_M
                    << ", \"shuffle_left_ms\": " << r.shuffle_left_ms
                    << ", \"shuffle_right_ms\": " << r.shuffle_right_ms
                    << ", \"open_keys_ms\": " << r.open_keys_ms
                    << ", \"phase1_mpc_ms\": " << r.phase1_mpc_ms
                    << ", \"local_match_ms\": " << r.local_match_ms
                    << ", \"local_convert_ms\": " << r.local_convert_ms
                    << ", \"wait_local_ms\": " << r.wait_local_ms
                    << ", \"broadcast_shape_ms\": " << r.broadcast_shape_ms
                    << ", \"close_idx_ms\": " << r.close_idx_ms
                    << ", \"recover_left_ms\": " << r.recover_left_ms
                    << ", \"recover_right_ms\": " << r.recover_right_ms
                    << ", \"output_shuffle_ms\": " << r.output_shuffle_ms
                    << ", \"phase3_mpc_ms\": " << r.phase3_mpc_ms
                    << ", \"mpc_compute_ms\": " << r.mpc_compute_ms
                    << ", \"total_op_ms\": " << r.total_op_ms
                    << "}" << (i + 1 < reps.size() ? "," : "") << "\n";
            }
            out << "  ]\n}\n";
            if (!out) throw std::runtime_error("Cannot write metrics.json");
            std::ifstream status("/proc/self/status");
            std::ofstream memory("memory_status.txt");
            memory << status.rdbuf();
        };

        write_metrics();

        if (final_output.size() != expected_cols || n != expected_M) {
            throw std::runtime_error("Output shape mismatch: cols=" +
                                     std::to_string(final_output.size()) + " rows=" +
                                     std::to_string(n) + " expected=(" +
                                     std::to_string(expected_cols) + "," +
                                     std::to_string(expected_M) + ")");
        }

        // Reveal final output on all 3 roles for exact multiset verification.
        std::vector<i64Matrix> plain(final_output.size());
        start = Clock::now();
        for (size_t c = 0; c < final_output.size(); ++c) {
            if (const auto p = std::get_if<i64Matrix>(&final_output[c])) {
                plain[c] = *p;
            } else {
                plain[c].resize(n, 1);
                if (n > 0) {
                    enc.revealAll(rt, std::get<si64Matrix>(final_output[c]), plain[c]).get();
                }
            }
        }
        reveal_ms = elapsed_ms(start);

        start = Clock::now();
        std::ofstream out("actual.i64", std::ios::binary);
        for (size_t i = 0; i < n; ++i) {
            for (const auto& col : plain) {
                i64 v = col(i, 0);
                out.write(reinterpret_cast<const char*>(&v), sizeof(v));
            }
        }
        out.close();
        if (!out) throw std::runtime_error("Cannot write actual.i64");
        write_ms = elapsed_ms(start);
        revealed = true;
        write_metrics();

        std::cout << "[MEASURED] role=" << role << " op=" << op << " M=" << n
                  << " rep0_total_ms=" << reps.front().total_op_ms << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << std::endl;
        return 3;
    }
}
