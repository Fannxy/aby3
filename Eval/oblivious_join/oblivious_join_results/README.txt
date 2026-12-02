ABY3 oblivious join operator cost calibration

Target: aby3-Feddb-Core/feddb.h::join (lines 183-186).
The production join implementation and frontend/main.cpp are unchanged.

Reproduce a fresh run from the ABY3 repository root:
  OUTDIR=Eval/oblivious_join_results_new bash Eval/oblivious_join_bench.sh
Defaults: 5 measured repeats plus 1 warm-up per case; h1/h2/h3; Release build.
The default Python is /usr/bin/python3.12 (numpy/scipy/matplotlib available here).
Optional environment: PYTHON, REPEAT, CASES, OUTDIR, BUILD_DIR, BUILD_JOBS,
SKIP_BUILD=1, FIT=0, TIMEOUT (seconds per party, default 7200).
The runner refuses an output directory containing prior timing data.

Refit existing samples without rerunning MPC:
  /usr/bin/python3.12 Eval/oblivious_join_cost_model.py --csv Eval/oblivious_join_results/timing.csv --plot

Import prediction helper from Eval/oblivious_join_cost_model.py:
  estimate_oblivious_join_ms(left_rows, right_rows, output_rows, model_path=None)
The return unit is milliseconds. The default model_path is this cost_model.json.
The required model form follows /root/join_time_models.py:
  T_ms(L,R,M) = a*M**b + c + d*(L**e + R**e)
Coefficients are fitted anew from this run, not copied from the reference.

Measurement design:
- 41 randomized-order cases: 35 training cases and 6 held-out cases.
- Input cardinalities 100..100000; output cardinalities 10..4096.
- One integer join key and one integer payload per input; payload is a row ID.
- Fixed-output input sweeps, fixed-input output sweeps, asymmetric cases,
  partial overlap and power-of-two many-to-many expansion.
- Timer encloses only join(); excludes startup, generation, sharing, copies,
  barriers, output reveal and verification. Existing operator timing-file
  writes remain inside the timer. They are isolated in work_role0/.
- timing.csv uses mean(max(role0_ms, role1_ms, role2_ms)) over repetitions.
  All individual party/iteration samples are retained in role0/1/2.csv.
- Every warm-up and timed output is checked for cardinality, matching keys,
  valid left/right payload IDs and absence of duplicate row pairs.
- Fit uses nonnegative amplitudes/intercept, exponents in [0.05,2.0], and
  multistart relative least squares. No outliers are silently discarded.
  The six test cases never participate in coefficient fitting.

Correctness restriction in the CURRENT operator:
  align_table calls bool_cipher_div_pow2(q, alpha1), where alpha1 is the
  left-side multiplicity of a matched key. Therefore alpha1 must be a power
  of two (including 1). The existing join_rand_test also has a -pow2 mode.
  Non-power-of-two multiplicities fail full result validation. The failing
  23x31/domain=4 case and logs are retained in ../oblivious_join_smoke_results/.
  The supported 32x31/domain=4 case passed; see
  ../oblivious_join_correctness_results/.
  All calibration cases satisfy the power-of-two precondition.

The model is conditional on this restriction and on the recorded hardware,
network, schema and source version. Empty joins and arbitrary key skew are
not calibrated. Extrapolation beyond the measured output range is unvalidated.
An initial large-output pilot was stopped after observing costly expansion;
its raw artifacts are in ../oblivious_join_initial_probe_results/ and are
NOT included in timing.csv or coefficient fitting.

Files after completion:
  cost_model.json: coefficients, training/holdout metrics and environment
  timing.csv: aggregated measurements, standard deviations and role means
  role0.csv, role1.csv, role2.csv: raw timing samples
  predictions.csv: measured and predicted cost, with per-point errors
  cost_model.png: fit, residuals and fixed-input output sweep
  environment.json: network configuration, hashes, build flags and run status
  cases.csv: exact sampled input-generation parameters and seeds
  report.txt: final numeric summary
