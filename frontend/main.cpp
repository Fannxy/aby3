#include <thread>
#include "feddb_runtime.h"
#include "runtime_paths.h"
#include "execution_timing.h"
#include <cstdlib>

int main(int argc, char** argv) {
    oc::CLP cmd(argc, argv);


    int role = -1;
    if (cmd.isSet("role")) {
        auto keys = cmd.getMany<int>("role");
        role = keys[0];
    }
    if (role < 0 || role > 2) {
        throw std::runtime_error("ABY3 --role must be 0, 1, or 2");
    }

    std::string timefile = "";
    if (cmd.isSet("timefile")) {
        auto tf = cmd.getMany<std::string>("timefile");
        timefile = tf[0];
    }

    std::cout << "start aby3: " << std::to_string(role) << std::endl;
    // Native Join helpers otherwise append diagnostic files inside operators.
    setenv("PII_FEDDB_DISABLE_OPERATOR_LOG", "1", 1);

    

    using pii_feddb_runtime::ExecutionClock;
    const auto t_setup_start = ExecutionClock::now();
    // Network setup, input files and shape exchange precede compute timing.
    IOService ios;
    Sh3Encryptor enc;
    Sh3Evaluator eval;
    Sh3Runtime runtime;
    // distribute_setup((u64)role, ios, enc, eval, runtime);
    basic_setup((u64)role, ios, enc, eval, runtime);

    feddb_codegen::synchronize(role, runtime);
    const auto t_read_start = ExecutionClock::now();

    pii_feddb_runtime::StringDictionary dictionary;
    if (role == 1) std::this_thread::sleep_for(std::chrono::seconds(2));
    auto input = feddb_codegen::load_plain("/root/pii_feddb/runs/e2e/timing-final/input.csv", {"int"}, role, 1,
        runtime, ',', dictionary);

    const auto t_read_end = ExecutionClock::now();
    feddb_codegen::synchronize(role, runtime);
    const auto t_compute_start = ExecutionClock::now();

    auto secret = feddb_codegen::close_mixed(role, 1, input, {false}, enc, runtime);
    auto opened = feddb_codegen::open_mixed(role, 0, secret, enc, runtime);

    const auto t_compute_end = ExecutionClock::now();
    // No output writer can delay another role's timed protocol operations.
    feddb_codegen::synchronize(role, runtime);
    const auto t_write_start = ExecutionClock::now();

    if (role == 2) std::this_thread::sleep_for(std::chrono::seconds(2));
    if (role == 0) feddb_codegen::save_plain("/root/pii_feddb/runs/e2e/timing-final/actual.csv", opened,
        {"int"}, ',', true, dictionary);

    const auto t_write_end = ExecutionClock::now();

    std::cout << "done aby3: " << std::to_string(role) << std::endl;

    if (!timefile.empty()) {
        pii_feddb_runtime::write_execution_timing(timefile + ".role" + std::to_string(role) + ".json",
            pii_feddb_runtime::seconds(t_compute_start, t_compute_end),
            pii_feddb_runtime::seconds(t_read_start, t_read_end),
            pii_feddb_runtime::seconds(t_write_start, t_write_end),
            pii_feddb_runtime::seconds(t_setup_start, t_read_start),
            pii_feddb_runtime::seconds(t_read_end, t_compute_start) +
                pii_feddb_runtime::seconds(t_compute_end, t_write_start));
    }

    return 0;
}
