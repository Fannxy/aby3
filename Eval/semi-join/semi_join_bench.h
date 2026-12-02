#pragma once
#include <cryptoTools/Common/CLP.h>

// Benchmark entry points. Called from semi_join_main.cpp.
// Command-line args (all optional, have defaults):
//   -role   <0|1|2>      party index (required)
//   -n1     <int>        left table row count  (default 1000)
//   -n2     <int>        right table row count (default 1000)
//   -key_cols  <int>     number of join key columns (default 1)
//   -other_cols <int>    number of non-key payload columns per table (default 1)
//   -repeat <int>        repetitions to average (default 1)
//   -outfile <path>      CSV file to append result row (role 0 only)
//
// Output CSV schema (appended by role 0):
//   op, n1, n2, key_cols, other_cols, repeat, elapsed_ms

// Benchmark for void semi_join(...)
int semi_join_bench(oc::CLP &cmd);

