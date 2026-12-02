#include "semi_join_bench.h"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <vector>

#include "../../aby3-Feddb-Core/feddb.h"
#include "../../aby3-Feddb-Core/utils.h"
#include "../../aby3-RTR/BuildingBlocks.h"
#include "../../aby3-RTR/debug.h"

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
