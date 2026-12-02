// One native semi_join() call over the exact previously measured join CSVs.
#include "../../../aby3-Feddb-Core/feddb.h"
#include <cryptoTools/Common/CLP.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <sys/resource.h>

using namespace aby3;
using namespace oc;
using Clock = std::chrono::steady_clock;

double milliseconds(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now()-start).count();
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
        for (size_t col=0; col<cols; ++col) {
            i64 value;
            if (!(stream >> value)) throw std::runtime_error("Invalid integer CSV");
            data(row,col)=value;
            if (col+1<cols) {
                char comma;
                if (!(stream >> comma) || comma!=',') throw std::runtime_error("Missing CSV comma");
            }
        }
        stream >> std::ws;
        if (!stream.eof()) throw std::runtime_error("Extra CSV columns");
        ++row;
    }
    if (row!=rows) throw std::runtime_error("CSV row count mismatch");
    return data;
}

int main(int argc, char** argv) {
    try {
        CLP cmd(argc,argv);
        const int role=cmd.get<int>("role");
        if (role<0 || role>2) throw std::runtime_error("role must be 0..2");
        size_t nl,nr,cl,cr,expected,join_m;
        std::ifstream meta(cmd.get<std::string>("metadata"));
        if (!(meta>>nl>>nr>>cl>>cr>>expected>>join_m))
            throw std::runtime_error("Invalid metadata");
        if (!nl || !nr || expected>nl || cl!=2 || (cr!=2 && cr!=3))
            throw std::runtime_error("Expected left semi-join input with widths 2/(2 or 3)");
        // The controller checks the hashes and derives this metadata from the CSVs.
        // Each owner reads only its own table; no full plaintext tables on role 2.
        auto start=Clock::now();
        i64Matrix left, right;
        if (role==0) left=read_csv(cmd.get<std::string>("left"),nl,cl);
        if (role==1) right=read_csv(cmd.get<std::string>("right"),nr,cr);
        const double read_ms=milliseconds(start);
        if (cmd.isSet("check-input-only")) {
            std::cout << "[INPUT_OK] role=" << role << "\n";
            return 0; // Offline parser/precondition checks: no network or join.
        }

        IOService ios;
        Sh3Encryptor enc;
        Sh3Evaluator eval;
        Sh3Runtime rt;
        start=Clock::now();
        basic_setup(role,ios,enc,eval,rt);
        const double setup_ms=milliseconds(start);
        start=Clock::now();
        auto share=[&](const i64Matrix& table, size_t rows, size_t cols, int owner) {
            std::vector<si64Matrix> result(cols);
            for (size_t c=0;c<cols;++c) {
                result[c].resize(rows,1);
                if (role==owner) {
                    i64Matrix column=table.col(c);
                    enc.localIntMatrix(rt,column,result[c]).get();
                } else enc.remoteIntMatrix(rt,result[c]).get();
            }
            return result;
        };
        auto l=share(left,nl,cl,0), r=share(right,nr,cr,1);
        left.resize(0,0); right.resize(0,0);
        std::vector<si64Matrix> lk,lo,rk,ro,result;
        lk.push_back(std::move(l[0])); rk.push_back(std::move(r[0]));
        for(size_t i=1;i<cl;++i) lo.push_back(std::move(l[i]));
        for(size_t i=1;i<cr;++i) ro.push_back(std::move(r[i]));
        const double share_ms=milliseconds(start);
        double augment_table_ms=-1;
        barrier(rt);
        start=Clock::now();
        semi_join(role,lk,lo,rk,ro,result,enc,eval,rt,&augment_table_ms);
        const double semi_join_ms=milliseconds(start); // No post-call barrier in timer.
        size_t n=result.empty()?0:result[0].rows();
        size_t nonzero_rows=0;
        double reveal_ms=0,write_ms=0;
        bool revealed=false;
        auto record=[&]() {
            rusage usage{}; getrusage(RUSAGE_SELF,&usage);
            std::ofstream out("metrics.json");
            out << std::fixed << std::setprecision(6)
                << "{\"role\":" << role << ",\"L\":" << nl << ",\"R\":" << nr
                << ",\"left_cols\":" << cl << ",\"right_cols\":" << cr
                << ",\"expected_semi_M\":" << expected << ",\"observed_rows\":" << n
                << ",\"output_cols\":" << result.size()
                << ",\"join_M\":" << join_m << ",\"observed_nonzero_rows\":" << nonzero_rows
                << ",\"semi_join_ms\":" << semi_join_ms << ",\"read_ms\":" << read_ms
                << ",\"augment_table_ms\":" << augment_table_ms
                << ",\"setup_ms\":" << setup_ms << ",\"share_ms\":" << share_ms
                << ",\"reveal_ms\":" << reveal_ms << ",\"write_ms\":" << write_ms
                << ",\"max_rss_kib\":" << usage.ru_maxrss
                << ",\"revealed\":" << (revealed?"true":"false") << "}\n";
            if (!out) throw std::runtime_error("Cannot write metrics");
            std::ifstream status("/proc/self/status");
            std::ofstream memory("memory_status.txt"); memory << status.rdbuf();
        };
        record(); // Retain call time even if shape/reveal/validation fails later.
        if (result.size()!=cl || n!=nl)
            throw std::runtime_error("Output shape mismatch");
        for(const auto& col:result) if(size_t(col.rows())!=n)
            throw std::runtime_error("Output column lengths differ");
        std::vector<i64Matrix> plain(result.size());
        start=Clock::now();
        for(size_t c=0;c<result.size();++c) {
            plain[c].resize(n,1);
            enc.revealAll(rt,result[c],plain[c]).get();
        }
        reveal_ms=milliseconds(start);
        for(size_t i=0;i<n;++i) {
            bool nonzero=false;
            for(const auto& col:plain) nonzero=nonzero || col(i,0)!=0;
            nonzero_rows+=nonzero;
        }
        start=Clock::now();
        // Native little-endian int64 rows on the recorded x86_64 environment.
        std::ofstream out("actual.i64",std::ios::binary);
        for(size_t i=0;i<n;++i) for(const auto& col:plain) {
            i64 v=col(i,0); out.write(reinterpret_cast<const char*>(&v),sizeof(v));
        }
        out.close();
        if (!out) throw std::runtime_error("Cannot write revealed output");
        write_ms=milliseconds(start); revealed=true; record();
        std::cout << "[MEASURED] role=" << role << " M=" << n
                  << " semi_join_ms=" << semi_join_ms << "; awaiting full multiset validation\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << std::endl;
        return 3;
    }
}
