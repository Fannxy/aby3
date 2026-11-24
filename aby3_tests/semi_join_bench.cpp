#include "semi_join_bench.h"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <vector>

#include "../aby3-Feddb-Core/feddb.h"
#include "../aby3-Feddb-Core/utils.h"
#include "../aby3-RTR/BuildingBlocks.h"
#include "../aby3-RTR/debug.h"

using namespace oc;
using namespace aby3;
using namespace std;

namespace {

// Read an integer CLI option, falling back to `def` when unset.
int opt_int(CLP &cmd, const std::string &name, int def) {
    if (cmd.isSet(name)) {
        auto v = cmd.getMany<int>(name);
        return v[0];
    }
    return def;
}

// Common 3-party setup.
struct Setup {
    IOService ios;
    Sh3Encryptor enc;
    Sh3Evaluator eval;
    Sh3Runtime runtime;
    int role;
};

void do_setup(Setup &s, int role) {
    s.role = role;
    basic_setup((u64)role, s.ios, s.enc, s.eval, s.runtime);
}

// Share each plaintext column into a secret-shared column.  role 0 owns the
// plaintext; roles 1/2 receive the remote shares.
void share_cols(int role, Sh3Runtime &runtime, Sh3Encryptor &enc,
                std::vector<i64Matrix> &plain, std::vector<si64Matrix> &shared) {
    shared.resize(plain.size());
    for (size_t i = 0; i < plain.size(); ++i) {
        shared[i].resize(plain[i].rows(), 1);
        if (role == 0) {
            enc.localIntMatrix(runtime, plain[i], shared[i]).get();
        } else {
            enc.remoteIntMatrix(runtime, shared[i]).get();
        }
    }
}

// Deterministic synthetic data.  Keys are drawn from [0, key_domain) so that
// the two tables overlap (match rate ~ key_domain/max(n1,n2)), which gives a
// realistic semi-join that actually retains some rows.
void build_tables(int role, Sh3Runtime &runtime, Sh3Encryptor &enc,
                  size_t n1, size_t n2, size_t key_cols, size_t other_cols,
                  std::vector<si64Matrix> &T1_key, std::vector<si64Matrix> &T1_other,
                  std::vector<si64Matrix> &T2_key, std::vector<si64Matrix> &T2_other) {
    // Only role 0 builds the plaintext; others get remote shares.
    std::vector<i64Matrix> P1_key(key_cols), P1_other(other_cols);
    std::vector<i64Matrix> P2_key(key_cols), P2_other(other_cols);
    if (role == 0) {
        // Fixed seed so all parties produce the same keys (only role 0 is
        // encrypted locally, but a deterministic key domain keeps the test
        // reproducible across reruns).
        std::mt19937_64 rng(0x5E3D2A1BULL);
        // Key domain roughly max(n1,n2)/2 so about half of T1's keys match T2.
        size_t key_domain = std::max<size_t>(2, std::max(n1, n2) / 2);
        for (size_t c = 0; c < key_cols; ++c) {
            P1_key[c].resize(n1, 1);
            P2_key[c].resize(n2, 1);
            for (size_t i = 0; i < n1; ++i) P1_key[c](i, 0) = (i64)(rng() % key_domain);
            for (size_t i = 0; i < n2; ++i) P2_key[c](i, 0) = (i64)(rng() % key_domain);
        }
        for (size_t c = 0; c < other_cols; ++c) {
            P1_other[c].resize(n1, 1);
            P2_other[c].resize(n2, 1);
            for (size_t i = 0; i < n1; ++i) P1_other[c](i, 0) = (i64)(rng() % 1000);
            for (size_t i = 0; i < n2; ++i) P2_other[c](i, 0) = (i64)(rng() % 1000);
        }
    } else {
        // sizes still need to match what role 0 sends
        for (size_t c = 0; c < key_cols; ++c) { P1_key[c].resize(n1, 1); P2_key[c].resize(n2, 1); }
        for (size_t c = 0; c < other_cols; ++c) { P1_other[c].resize(n1, 1); P2_other[c].resize(n2, 1); }
    }
    share_cols(role, runtime, enc, P1_key, T1_key);
    share_cols(role, runtime, enc, P1_other, T1_other);
    share_cols(role, runtime, enc, P2_key, T2_key);
    share_cols(role, runtime, enc, P2_other, T2_other);
}

// Append one row to the CSV output (role 0 only).
void append_csv(const std::string &path, const std::string &op,
                size_t n1, size_t n2, size_t key_cols, size_t other_cols,
                int repeat, double elapsed_ms) {
    if (path.empty()) return;
    std::ofstream out(path, std::ios::app);
    if (!out) return;
    // If the file is empty/new, write a header first.
    std::ifstream in(path);
    bool has_content = in.peek() != std::char_traits<char>::eof();
    in.close();
    if (!has_content) {
        out << "op,n1,n2,key_cols,other_cols,repeat,elapsed_ms\n";
    }
    out << op << "," << n1 << "," << n2 << "," << key_cols << ","
        << other_cols << "," << repeat << "," << std::fixed
        << std::setprecision(3) << elapsed_ms << "\n";
    out.flush();
}

}  // namespace

// ---------------------------------------------------------------------------
// semi_join benchmark
// ---------------------------------------------------------------------------
int semi_join_bench(CLP &cmd) {
    int role = opt_int(cmd, "role", -1);
    if (role < 0) throw std::runtime_error(LOCATION);
    size_t n1 = (size_t)opt_int(cmd, "n1", 1000);
    size_t n2 = (size_t)opt_int(cmd, "n2", 1000);
    size_t key_cols = (size_t)opt_int(cmd, "key_cols", 1);
    size_t other_cols = (size_t)opt_int(cmd, "other_cols", 1);
    int repeat = opt_int(cmd, "repeat", 1);
    std::string outfile;
    if (cmd.isSet("outfile")) outfile = cmd.getMany<std::string>("outfile")[0];

    if (role == 0) {
        debug_info("RUN semi_join_bench n1=" + std::to_string(n1) +
                    " n2=" + std::to_string(n2) +
                    " key_cols=" + std::to_string(key_cols) +
                    " other_cols=" + std::to_string(other_cols) +
                    " repeat=" + std::to_string(repeat));
    }

    Setup s;
    do_setup(s, role);

    std::vector<si64Matrix> T1_key, T1_other, T2_key, T2_other;
    build_tables(role, s.runtime, s.enc, n1, n2, key_cols, other_cols,
                 T1_key, T1_other, T2_key, T2_other);

    // Warm up the network/runtime with one untimed run so the first timed
    // iteration isn't penalized by connection startup.
    {
        std::vector<si64Matrix> tmp;
        semi_join(role, T1_key, T1_other, T2_key, T2_other, tmp,
                  s.enc, s.eval, s.runtime);
    }

    double best_ms = 1e18, sum_ms = 0.0;
    for (int it = 0; it < repeat; ++it) {
        std::vector<si64Matrix> T_semi;
        auto t0 = std::chrono::high_resolution_clock::now();
        semi_join(role, T1_key, T1_other, T2_key, T2_other, T_semi,
                  s.enc, s.eval, s.runtime);
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        sum_ms += ms;
        best_ms = std::min(best_ms, ms);
    }
    double avg_ms = sum_ms / std::max(1, repeat);

    if (role == 0) {
        std::cout << "[semi_join] n1=" << n1 << " n2=" << n2
                  << " key_cols=" << key_cols << " other_cols=" << other_cols
                  << " repeat=" << repeat
                  << " avg=" << std::fixed << std::setprecision(3) << avg_ms
                  << "ms best=" << best_ms << "ms\n";
        append_csv(outfile, "semi_join", n1, n2, key_cols, other_cols,
                   repeat, avg_ms);
    }
    return 0;
}

// ---------------------------------------------------------------------------
// join_agg benchmark configured as a semi-join (ORQ-style).
//
// We exercise join_agg with a COUNT spec over a left-outer join: each left
// row gets a count of matching right rows.  This is the ORQ paper's semi-join
// realization, and gives a cost point comparable to semi_join().
// ---------------------------------------------------------------------------
int join_agg_semijoin_bench(CLP &cmd) {
    int role = opt_int(cmd, "role", -1);
    if (role < 0) throw std::runtime_error(LOCATION);
    size_t n1 = (size_t)opt_int(cmd, "n1", 1000);
    size_t n2 = (size_t)opt_int(cmd, "n2", 1000);
    size_t key_cols = (size_t)opt_int(cmd, "key_cols", 1);
    size_t other_cols = (size_t)opt_int(cmd, "other_cols", 1);
    int repeat = opt_int(cmd, "repeat", 1);
    std::string outfile;
    if (cmd.isSet("outfile")) outfile = cmd.getMany<std::string>("outfile")[0];

    if (role == 0) {
        debug_info("RUN join_agg_semijoin_bench n1=" + std::to_string(n1) +
                    " n2=" + std::to_string(n2) +
                    " key_cols=" + std::to_string(key_cols) +
                    " other_cols=" + std::to_string(other_cols) +
                    " repeat=" + std::to_string(repeat));
    }

    Setup s;
    do_setup(s, role);

    // join_agg treats T_left as PK table, T_right as FK table.  For a
    // semi-join we keep one left payload column and ask for a COUNT of
    // matching right rows.
    std::vector<si64Matrix> Lkey, Lother, Rkey, Rother;
    build_tables(role, s.runtime, s.enc, n1, n2, key_cols, other_cols,
                 Lkey, Lother, Rkey, Rother);

    // ORQ semi-join spec: COUNT of matches, written into a fresh dst column.
    // We keep at least one left payload column (needed by join_agg's layout).
    // dst_col = key_cols + other_cols  points just past the payload, which is
    // where join_agg appends the aggregate result before VALID.
    JoinOptions opt;
    opt.left_outer = true;     // keep unmatched left rows (count 0)
    opt.right_outer = false;
    opt.anti = false;
    opt.trim_invalid = false;
    std::vector<JoinAggSpec> spec = {{JoinAggFunc::COUNT, 0, (int)(key_cols + other_cols)}};

    // Warm up.
    {
        std::vector<si64Matrix> tmp;
        join_agg(role, Lkey, Lother, Rkey, Rother, spec, opt, tmp,
                 s.enc, s.eval, s.runtime);
    }

    double best_ms = 1e18, sum_ms = 0.0;
    for (int it = 0; it < repeat; ++it) {
        std::vector<si64Matrix> T_joined;
        auto t0 = std::chrono::high_resolution_clock::now();
        join_agg(role, Lkey, Lother, Rkey, Rother, spec, opt, T_joined,
                 s.enc, s.eval, s.runtime);
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        sum_ms += ms;
        best_ms = std::min(best_ms, ms);
    }
    double avg_ms = sum_ms / std::max(1, repeat);

    if (role == 0) {
        std::cout << "[join_agg_semijoin] n1=" << n1 << " n2=" << n2
                  << " key_cols=" << key_cols << " other_cols=" << other_cols
                  << " repeat=" << repeat
                  << " avg=" << std::fixed << std::setprecision(3) << avg_ms
                  << "ms best=" << best_ms << "ms\n";
        append_csv(outfile, "join_agg_semijoin", n1, n2, key_cols, other_cols,
                   repeat, avg_ms);
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Correctness check: run semi_join and join_agg on the same input, compare
// which left-table rows each operator marks as "matched".
//
// semi_join output layout: [key_cols | other_cols], n1 rows.
//   Unmatched rows are zeroed; matched rows keep original values.
//   We use keys in [1, key_domain] (never 0), so zero key => unmatched.
//
// join_agg (COUNT, left_outer) output layout:
//   [key_cols | left_other_cols | COUNT_col | VALID_col], n1 rows.
//   COUNT_col(i) > 0  <=>  row i matched.
//
// A case passes if the two match-masks agree on every row.
// ---------------------------------------------------------------------------
int semi_join_correctness_check(CLP &cmd) {
    int role = opt_int(cmd, "role", -1);
    if (role < 0) throw std::runtime_error(LOCATION);

    if (role == 0) debug_info("RUN semi_join_correctness_check");

    // ── helper lambdas ────────────────────────────────────────────────────
    // join_agg requires T_left to be a PK table (unique keys); semi_join has
    // no uniqueness constraint.  To compare both operators fairly we always
    // give T_1 / T_left a permutation of [1..n1] as keys (guaranteed unique),
    // and draw T_2 / T_right keys from [1..n1] so they reference valid PK values.
    // "zero key" is therefore never a valid key, and semi_join's zeroing of
    // unmatched rows is unambiguously detectable.

    // Make T_left (PK side): each key column is a shuffled permutation of [1..n].
    auto make_pk_plain = [](size_t n, size_t key_cols, size_t other_cols, uint64_t seed)
        -> std::pair<std::vector<i64Matrix>, std::vector<i64Matrix>>
    {
        std::mt19937_64 rng(seed);
        std::vector<i64Matrix> keys(key_cols), others(other_cols);
        // Build a permutation for each key column independently so composite
        // keys are still unique as tuples (each col is a permutation).
        for (size_t c = 0; c < key_cols; ++c) {
            keys[c].resize(n, 1);
            std::vector<i64> perm(n);
            std::iota(perm.begin(), perm.end(), 1);  // [1..n]
            std::shuffle(perm.begin(), perm.end(), rng);
            for (size_t i = 0; i < n; ++i)
                keys[c](i, 0) = perm[i];
        }
        for (size_t c = 0; c < other_cols; ++c) {
            others[c].resize(n, 1);
            for (size_t i = 0; i < n; ++i)
                others[c](i, 0) = (i64)(rng() % 1000) + 1;
        }
        return {keys, others};
    };

    // Make T_right (FK side): each key column is drawn from [1..pk_n] so that
    // keys are valid FK references.  Duplicates allowed (FK does not require
    // uniqueness).
    auto make_fk_plain = [](size_t n, size_t key_cols, size_t other_cols,
                            uint64_t seed, size_t pk_n)
        -> std::pair<std::vector<i64Matrix>, std::vector<i64Matrix>>
    {
        std::mt19937_64 rng(seed);
        std::vector<i64Matrix> keys(key_cols), others(other_cols);
        for (size_t c = 0; c < key_cols; ++c) {
            keys[c].resize(n, 1);
            for (size_t i = 0; i < n; ++i)
                keys[c](i, 0) = (i64)(rng() % pk_n) + 1; // [1..pk_n]
        }
        for (size_t c = 0; c < other_cols; ++c) {
            others[c].resize(n, 1);
            for (size_t i = 0; i < n; ++i)
                others[c](i, 0) = (i64)(rng() % 1000) + 1;
        }
        return {keys, others};
    };

    // Encrypt plain columns; role 0 owns the data.
    auto encrypt = [&](Setup &s,
                       std::vector<i64Matrix> &plain,
                       std::vector<si64Matrix> &shared) {
        share_cols(s.role, s.runtime, s.enc, plain, shared);
    };

    // Reveal a vector of si64Matrix columns → i64Matrix columns.
    auto reveal_all = [&](Setup &s, std::vector<si64Matrix> &cols)
        -> std::vector<i64Matrix>
    {
        std::vector<i64Matrix> out(cols.size());
        for (size_t i = 0; i < cols.size(); ++i) {
            out[i].resize(cols[i].rows(), 1);
            s.enc.revealAll(s.runtime, cols[i], out[i]).get();
        }
        return out;
    };

    // Extract match mask from semi_join output.
    // A row is matched iff its first key column is non-zero.
    auto mask_from_semijoin = [](const std::vector<i64Matrix> &res, size_t n)
        -> std::vector<bool>
    {
        std::vector<bool> mask(n, false);
        for (size_t i = 0; i < n; ++i)
            mask[i] = (res[0](i, 0) != 0);
        return mask;
    };

    // Extract match mask from join_agg COUNT output.
    // Output columns: [key_cols | left_other | COUNT | VALID]
    // COUNT is at index key_cols + left_other_cols.
    auto mask_from_joinagg = [](const std::vector<i64Matrix> &res,
                                size_t n, size_t count_col_idx)
        -> std::vector<bool>
    {
        std::vector<bool> mask(n, false);
        for (size_t i = 0; i < n; ++i)
            mask[i] = (res[count_col_idx](i, 0) > 0);
        return mask;
    };

    // ── test cases ────────────────────────────────────────────────────────
    // T_left = PK table (unique keys, size n1); T_right = FK table (size n2,
    // keys drawn from [1..n1]).  This satisfies join_agg's PK-FK contract while
    // also being a valid input for semi_join.
    struct Case {
        std::string name;
        size_t n1, n2, key_cols, other_cols;
        uint64_t seed;
    };

    std::vector<Case> cases = {
        // Hand-crafted small cases
        {"tiny",             5,    6,  1, 1, 0xAA},
        {"asymmetric-small", 10,   3,  1, 1, 0xDD},
        {"asymmetric-large", 10,  30,  1, 1, 0xEE},
        {"multi-key",        8,   12,  2, 2, 0xFF},
        // Medium random cases
        {"rand-100x100",   100,  100,  1, 1, 0x11},
        {"rand-200x50",    200,   50,  1, 1, 0x22},
        {"rand-50x200",     50,  200,  1, 1, 0x33},
        {"rand-500x500",   500,  500,  1, 2, 0x44},
        {"rand-1000x200", 1000,  200,  1, 1, 0x55},
    };

    int fail_count = 0;

    for (auto &tc : cases) {
        Setup s;
        do_setup(s, role);

        // PK table: unique keys [1..n1]; FK table: keys drawn from [1..n1]
        auto [P1k, P1o] = make_pk_plain(tc.n1, tc.key_cols, tc.other_cols, tc.seed);
        auto [P2k, P2o] = make_fk_plain(tc.n2, tc.key_cols, tc.other_cols, tc.seed ^ 0xF, tc.n1);

        std::vector<si64Matrix> T1k, T1o, T2k, T2o;
        encrypt(s, P1k, T1k);
        encrypt(s, P1o, T1o);
        encrypt(s, P2k, T2k);
        encrypt(s, P2o, T2o);

        // ── run semi_join ─────────────────────────────────────────────────
        std::vector<si64Matrix> sj_out;
        semi_join(role, T1k, T1o, T2k, T2o, sj_out, s.enc, s.eval, s.runtime);
        auto sj_plain = reveal_all(s, sj_out);
        auto mask_sj = mask_from_semijoin(sj_plain, tc.n1);

        // ── run join_agg as semi-join (COUNT, left_outer) ─────────────────
        JoinOptions opt;
        opt.left_outer    = true;
        opt.right_outer   = false;
        opt.anti          = false;
        opt.trim_invalid  = false;
        // COUNT dst column is right after [keys | left_other]
        size_t count_col = tc.key_cols + tc.other_cols;
        std::vector<JoinAggSpec> spec = {{JoinAggFunc::COUNT, 0, (int)count_col}};

        std::vector<si64Matrix> ja_out;
        join_agg(role, T1k, T1o, T2k, T2o, spec, opt, ja_out,
                 s.enc, s.eval, s.runtime);
        auto ja_plain = reveal_all(s, ja_out);
        auto mask_ja = mask_from_joinagg(ja_plain, tc.n1, count_col);

        // ── compare (role 0 only) ─────────────────────────────────────────
        if (role == 0) {
            bool ok = (mask_sj == mask_ja);
            if (ok) {
                // Count how many rows matched for a sanity print
                int matched = 0;
                for (bool b : mask_sj) if (b) ++matched;
                std::cout << "\033[32m[PASS]\033[0m " << tc.name
                          << "  n1=" << tc.n1 << " n2=" << tc.n2
                          << " matched=" << matched << "/" << tc.n1 << "\n";
            } else {
                ++fail_count;
                std::cout << "\033[31m[FAIL]\033[0m " << tc.name
                          << "  n1=" << tc.n1 << " n2=" << tc.n2 << "\n";
                // Print first 20 differing rows
                int shown = 0;
                for (size_t i = 0; i < tc.n1 && shown < 20; ++i) {
                    if (mask_sj[i] != mask_ja[i]) {
                        std::cout << "  row " << i
                                  << ": semi_join=" << mask_sj[i]
                                  << " join_agg=" << mask_ja[i]
                                  << "  key0=" << sj_plain[0](i, 0)
                                  << "  ja_count=" << ja_plain[count_col](i, 0)
                                  << "\n";
                        ++shown;
                    }
                }
            }
        }
    }

    if (role == 0) {
        if (fail_count == 0) {
            debug_info("\033[32m ALL correctness cases PASSED \033[0m\n");
        } else {
            debug_info("\033[31m " + std::to_string(fail_count) + " case(s) FAILED \033[0m\n");
        }
    }
    return fail_count > 0 ? 1 : 0;
}
