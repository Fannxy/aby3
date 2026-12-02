// Semi-join benchmark entry point.
// Build target: semi_join_bench (see this directory's CMakeLists.txt).
// Then run via Eval/semi-join/semi_join_bench.sh.
//
// Mandatory flag:
//   -role <0|1|2>
//
// Benchmark selector:
//   -bench semi_join           -> run semi_join() benchmark
//
// Optional tuning flags (see semi_join_bench.h):
//   -n1 <int>          left table rows  (default 1000)
//   -n2 <int>          right table rows (default 1000)
//   -key_cols <int>    join key columns (default 1)
//   -other_cols <int>  payload columns  (default 1)
//   -repeat <int>      timed iterations (default 1)
//   -outfile <path>    CSV output path  (role 0 only)

#include <stdexcept>
#include <string>

#include <cryptoTools/Common/CLP.h>

#include "semi_join_bench.h"

using namespace oc;

int main(int argc, char **argv) {
    CLP cmd(argc, argv);

    std::string bench;
    if (cmd.isSet("bench")) {
        bench = cmd.getMany<std::string>("bench")[0];
    } else {
        throw std::runtime_error(
            "Usage: -bench semi_join -role <0|1|2> "
            "[-n1 N] [-n2 N] [-key_cols K] [-other_cols O] "
            "[-repeat R] [-outfile PATH]");
    }

    if (bench == "semi_join") {
        return semi_join_bench(cmd);
    } else {
        throw std::runtime_error("Unknown -bench value: " + bench +
                                 ". Choose semi_join.");
    }
}
