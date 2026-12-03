#pragma once
#include <chrono>
#include <fstream>
#include <iomanip>
#include <string>

namespace pii_feddb_runtime {
using ExecutionClock = std::chrono::steady_clock;
inline double seconds(ExecutionClock::time_point start, ExecutionClock::time_point end) {
    return std::chrono::duration<double>(end - start).count();
}

// Written only after successful output persistence. Each MPC role has its own
// file; the controller aggregates after all processes exit, without polling or
// deleting another role's snapshots. Read includes boundary shape exchange.
inline void write_execution_timing(const std::string& path, double compute,
        double read, double write, double setup = 0, double synchronization = 0) {
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path);
    file << std::fixed << std::setprecision(9)
         << "{\"compute_s\":" << compute << ",\"input_prepare_s\":" << read
         << ",\"output_write_s\":" << write << ",\"network_setup_s\":" << setup
         << ",\"synchronization_s\":" << synchronization << "}\n";
}
}
