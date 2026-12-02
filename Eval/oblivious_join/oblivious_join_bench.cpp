// Synthetic, single-key / one-payload-per-side benchmark of feddb.h::join.
// Input CSV: case_id,split,n1,n2,domain,match_keys,seed
// Positive keys are balanced over domain buckets. Only match_keys buckets
// overlap; distinct row-ID payloads allow full multiset correctness checking.
#include "../../aby3-Feddb-Core/feddb.h"
#include <cryptoTools/Common/CLP.h>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

using namespace oc;
using namespace aby3;

struct Case {
    std::string id, split;
    size_t n1, n2, domain, matches;
    uint64_t seed;
    size_t target = 0;
    std::string groups;
    bool exact = false;
};

void require_power_of_two(const Case& c) {
    auto check = [&](size_t n) {
        if (!n || (n & (n-1)))
            throw std::runtime_error(c.id + ": matching left-key multiplicity must be a power of two");
    };
    if (c.exact) {
        std::istringstream groups(c.groups);
        std::string token;
        while (std::getline(groups, token, ';')) {
            std::replace(token.begin(), token.end(), ':', ' ');
            std::istringstream group(token);
            size_t left, right, count;
            if (!(group >> left >> right >> count) || !right || !count)
                throw std::runtime_error("Invalid exact-output group: " + token);
            check(left);
        }
    } else {
        const size_t matched = std::min(c.matches, std::min(c.n1, c.n2));
        const size_t base = c.n1/c.domain, remainder = c.n1%c.domain;
        if (std::min(matched, remainder)) check(base+1);
        if (matched > remainder) check(base);
    }
}

std::vector<Case> read_cases(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot read cases: " + path);
    std::vector<Case> cases;
    std::string line;
    std::getline(in, line);
    bool exact = line == "case_id,split,n1,n2,target_output_rows,seed,groups";
    if (!exact && line != "case_id,split,n1,n2,domain,match_keys,seed")
        throw std::runtime_error("Unexpected cases CSV header");
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        Case c{};
        c.exact = exact;
        if (exact) row >> c.id >> c.split >> c.n1 >> c.n2 >> c.target >> c.seed >> c.groups;
        else row >> c.id >> c.split >> c.n1 >> c.n2 >> c.domain >> c.matches >> c.seed;
        if (!row || !c.n1 || !c.n2
            || (!exact && (!c.domain || c.matches > c.domain))
            || (exact && (!c.target || c.target > 10000000))
            || c.n1 > 100000000 || c.n2 > 100000000)
            throw std::runtime_error("Invalid case: " + line);
        require_power_of_two(c); // Reject unsupported input before MPC setup.
        cases.push_back(c);
    }
    if (cases.empty()) throw std::runtime_error("Empty case list");
    return cases;
}

// All-party barrier, outside the measured interval.
void barrier(Sh3Runtime& rt) {
    int token = 1, received = 0;
    rt.mComm.mNext.asyncSendCopy(token);
    rt.mComm.mPrev.recv(received);
    rt.mComm.mPrev.asyncSendCopy(token);
    rt.mComm.mNext.recv(received);
}

int main(int argc, char** argv) {
    try {
        CLP cmd(argc, argv);
        int role = cmd.get<int>("role");
        int repeat = cmd.isSet("repeat") ? cmd.get<int>("repeat") : 5;
        int warmup = cmd.isSet("warmup") ? cmd.get<int>("warmup") : 1;
        if (role < 0 || role > 2 || repeat < 1 || warmup < 0)
            throw std::runtime_error("role must be 0..2; repeat must be positive; warmup must be nonnegative");
        auto cases = read_cases(cmd.get<std::string>("cases"));
        std::ofstream csv(cmd.get<std::string>("outfile"));
        if (!csv) throw std::runtime_error("Cannot open output CSV");
        csv << "case_id,split,op,n1,n2,output_rows,domain,match_keys,seed,key_cols,other_cols,role,iteration,elapsed_ms,verified,construction,observed_output_rows\n";

        IOService ios;
        Sh3Encryptor enc;
        Sh3Evaluator eval;
        Sh3Runtime runtime;
        basic_setup(role, ios, enc, eval, runtime);

        for (const auto& c : cases) {
            i64Matrix lk(c.n1, 1), lp(c.n1, 1), rk(c.n2, 1), rp(c.n2, 1);
            std::vector<i64> left_keys(c.n1), right_keys(c.n2);
            std::mt19937_64 rng(c.seed);
            size_t expected = 0;
            if (c.exact) {
                // Compact matching groups: left_count:right_count:number_of_keys.
                size_t li = 0, ri = 0;
                i64 key = 1;
                std::istringstream groups(c.groups);
                std::string token;
                while (std::getline(groups, token, ';')) {
                    std::replace(token.begin(), token.end(), ':', ' ');
                    std::istringstream group(token);
                    size_t a, b, count;
                    if (!(group >> a >> b >> count) || !a || !b || !count
                        || a > c.n1 || b > c.n2 || count > c.n1 / a || count > c.n2 / b
                        || a * count > c.n1-li || b * count > c.n2-ri)
                        throw std::runtime_error("Invalid exact-output group: " + token);
                    expected += a*b*count;
                    for (size_t j = 0; j < count; ++j, ++key) {
                        std::fill_n(left_keys.begin()+li, a, key); li += a;
                        std::fill_n(right_keys.begin()+ri, b, key); ri += b;
                    }
                }
                // Disjoint unique keys pad both inputs to the exact requested sizes.
                for (; li < c.n1; ++li) left_keys[li] = key++;
                for (; ri < c.n2; ++ri) right_keys[ri] = key++;
                if (expected != c.target) throw std::runtime_error("Generated cardinality differs from target");
            } else {
                for (size_t i = 0; i < c.n1; ++i) left_keys[i] = i % c.domain + 1;
                for (size_t i = 0; i < c.n2; ++i) {
                    size_t bucket = i % c.domain;
                    right_keys[i] = bucket < c.matches ? bucket + 1 : c.domain + bucket + 1;
                }
                for (size_t k = 0; k < std::min(c.matches, std::min(c.n1, c.n2)); ++k)
                    expected += (c.n1/c.domain + (k < c.n1%c.domain))
                              * (c.n2/c.domain + (k < c.n2%c.domain));
            }
            std::shuffle(left_keys.begin(), left_keys.end(), rng);
            std::shuffle(right_keys.begin(), right_keys.end(), rng);
            for (size_t i = 0; i < c.n1; ++i) {
                lk(i, 0) = left_keys[i]; lp(i, 0) = i + 1;
            }
            for (size_t i = 0; i < c.n2; ++i) {
                rk(i, 0) = right_keys[i]; rp(i, 0) = i + 1;
            }
            if (expected > 10000000) throw std::runtime_error("Output exceeds benchmark's 10M-row guard");

            std::vector<si64Matrix> Lk(1), Lp(1), Rk(1), Rp(1);
            auto share = [&](i64Matrix& plain, si64Matrix& secret) {
                secret.resize(plain.rows(), 1);
                if (role == 0) enc.localIntMatrix(runtime, plain, secret).get();
                else enc.remoteIntMatrix(runtime, secret).get();
            };
            share(lk, Lk[0]); share(lp, Lp[0]); share(rk, Rk[0]); share(rp, Rp[0]);

            // One warm-up followed by repeats. Verify every result after timing;
            // cardinality + valid key/payload pairs + no duplicate pair implies
            // exact equality with the plaintext join multiset.
            for (int iteration = -warmup; iteration < repeat; ++iteration) {
                // Protect repetitions even if an operator starts mutating inputs.
                auto lk_copy = Lk, lp_copy = Lp, rk_copy = Rk, rp_copy = Rp;
                std::vector<si64Matrix> result;
                barrier(runtime);
                auto start = std::chrono::steady_clock::now();
                join(role, lk_copy, lp_copy, rk_copy, rp_copy, result, enc, eval, runtime);
                double elapsed = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - start).count();
                auto record = [&](bool verified) {
                    if (iteration < 0) return;
                    csv << c.id << ',' << c.split << ",oblivious_join," << c.n1 << ',' << c.n2
                        << ',' << expected << ',' << c.domain << ',' << c.matches << ',' << c.seed
                        << ",1,1," << role << ',' << iteration << ',' << std::fixed
                        << std::setprecision(6) << elapsed << ',' << int(verified) << ','
                        << (c.exact ? "exact_groups" : "balanced_domain") << ','
                        << (result.empty() ? 0 : result[0].rows()) << '\n';
                    csv.flush();
                    if (!csv) throw std::runtime_error("Writing timing CSV failed");
                };
                bool valid = result.size() == 3;
                for (auto& col : result) valid = valid && size_t(col.rows()) == expected;
                if (!valid) {
                    record(false);
                    throw std::runtime_error("Output shape mismatch: " + c.id);
                }
                std::vector<i64Matrix> plain(3);
                for (size_t j = 0; j < 3; ++j) {
                    plain[j].resize(expected, 1);
                    enc.revealAll(runtime, result[j], plain[j]).get();
                }
                std::unordered_set<uint64_t> pairs;
                pairs.reserve(expected);
                for (size_t i = 0; i < expected; ++i) {
                    i64 key = plain[0](i, 0), l = plain[1](i, 0), r = plain[2](i, 0);
                    if (l < 1 || l > i64(c.n1) || r < 1 || r > i64(c.n2)
                        || left_keys[l-1] != key || right_keys[r-1] != key
                        || !pairs.insert(uint64_t(l-1) * c.n2 + r-1).second) {
                        record(false);
                        throw std::runtime_error("Output content mismatch: " + c.id
                            + " at row " + std::to_string(i) + "; key=" + std::to_string(key)
                            + ", left_id=" + std::to_string(l) + ", right_id=" + std::to_string(r));
                    }
                }
                record(true);
                if (role == 0) std::cout << "[PASS] " << c.id << " L=" << c.n1 << " R=" << c.n2
                    << " M=" << expected << " iteration=" << iteration << " ms=" << elapsed << std::endl;
            }
        }
        barrier(runtime);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "oblivious_join_bench: " << e.what() << std::endl;
        return 1;
    }
}
