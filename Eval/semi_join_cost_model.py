#!/usr/bin/env python3
"""
semi_join_cost_model.py
=======================
Reads the timing CSV produced by semi_join_bench.sh and fits a cost model for
each of the two operators:

    T(n1, n2) = a * (n1 + n2) * log2(n1 + n2) + b * (n1 + n2) + c

This O(N log N) form matches the sort-based semi-join / ORQ join-agg
construction used by the ABY3 FedDB operators.

For the RPT planner the returned cost is in milliseconds so the query
optimizer can compare it directly against other operator costs.

Usage
-----
    python3 semi_join_cost_model.py --csv Eval/semi_join_results/timing.csv

Optional flags:
    --plot          save a PNG scatter+fit plot next to the CSV
    --out  <path>   write the fitted coefficients to a JSON file
                    (default: same dir as CSV, named cost_model.json)

Output (stdout + JSON)
------
Per operator:
    a, b, c          regression coefficients (ms)
    R²               goodness of fit
    formula          human-readable cost expression

The JSON is meant to be imported by the RPT cost estimator:
    {
      "semi_join":         {"a": ..., "b": ..., "c": ..., "r2": ...},
      "join_agg_semijoin": {"a": ..., "b": ..., "c": ..., "r2": ...}
    }
"""

import argparse
import json
import math
import os
import sys
import csv

# numpy / scipy are standard on the target machine; scipy.optimize is used for
# a simple 3-parameter least-squares fit so we avoid a heavy dependency.
try:
    import numpy as np
    from scipy.optimize import curve_fit
    from scipy.stats import pearsonr
except ImportError:
    sys.exit("numpy and scipy are required.  Install with:  pip install numpy scipy")


# ---------------------------------------------------------------------------
# Cost model function
# ---------------------------------------------------------------------------
def cost_model(X, a, b, c):
    """
    X is a 2-row array: X[0]=n1, X[1]=n2.
    Returns predicted elapsed_ms.
    """
    n1, n2 = X[0], X[1]
    N = n1 + n2
    # guard log(0)
    logN = np.log2(np.maximum(N, 2))
    return a * N * logN + b * N + c


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
def load_csv(path: str):
    """Return a list of dicts from the timing CSV."""
    rows = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows


def group_by_op(rows):
    groups = {}
    for row in rows:
        op = row["op"]
        groups.setdefault(op, []).append(row)
    return groups


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------
def fit_op(rows):
    n1_arr = np.array([float(r["n1"]) for r in rows])
    n2_arr = np.array([float(r["n2"]) for r in rows])
    y = np.array([float(r["elapsed_ms"]) for r in rows])

    X = np.vstack([n1_arr, n2_arr])

    try:
        popt, _ = curve_fit(
            cost_model, X, y,
            p0=[1e-4, 1e-2, 100.0],
            maxfev=20000,
            bounds=([0, 0, 0], [np.inf, np.inf, np.inf]),
        )
    except RuntimeError as e:
        print(f"  WARNING: curve_fit did not converge: {e}")
        popt = [0.0, 0.0, float(np.mean(y))]

    a, b, c = popt
    y_pred = cost_model(X, a, b, c)
    ss_res = np.sum((y - y_pred) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    return {"a": float(a), "b": float(b), "c": float(c), "r2": float(r2)}


# ---------------------------------------------------------------------------
# Optional plotting
# ---------------------------------------------------------------------------
def make_plot(groups, coeffs, csv_path: str):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; skipping plot.")
        return

    outpath = os.path.splitext(csv_path)[0] + "_cost_model.png"
    fig, axes = plt.subplots(1, len(groups), figsize=(7 * len(groups), 5), squeeze=False)
    fig.suptitle("Semi-join cost model fit  (n1 = n2 diagonal)", fontsize=13)

    for ax, (op, rows) in zip(axes[0], groups.items()):
        # Diagonal slice: n1 == n2 (or closest pairs)
        n1a = np.array([float(r["n1"]) for r in rows])
        n2a = np.array([float(r["n2"]) for r in rows])
        ya = np.array([float(r["elapsed_ms"]) for r in rows])

        ax.scatter(n1a + n2a, ya, alpha=0.65, label="measured", zorder=3)

        N_fit = np.linspace(200, float(n1a.max() + n2a.max()), 300)
        c = coeffs[op]
        y_fit = cost_model(
            np.vstack([N_fit / 2, N_fit / 2]),
            c["a"], c["b"], c["c"]
        )
        ax.plot(N_fit, y_fit, "r-", linewidth=2,
                label=f"fit R²={c['r2']:.4f}")

        ax.set_title(op)
        ax.set_xlabel("n1 + n2  (total rows)")
        ax.set_ylabel("elapsed (ms)")
        ax.legend()
        ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(outpath, dpi=120)
    print(f"Plot saved: {outpath}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Fit semi-join cost models from benchmark CSV")
    parser.add_argument("--csv",  required=True, help="Path to timing.csv")
    parser.add_argument("--plot", action="store_true", help="Save a PNG plot")
    parser.add_argument("--out",  default=None,
                        help="JSON output path (default: <csv_dir>/cost_model.json)")
    args = parser.parse_args()

    if not os.path.isfile(args.csv):
        sys.exit(f"CSV not found: {args.csv}")

    rows = load_csv(args.csv)
    if not rows:
        sys.exit("CSV is empty.")

    groups = group_by_op(rows)
    coeffs = {}

    print(f"\nLoaded {len(rows)} data points from {args.csv}")
    print(f"Operators found: {list(groups.keys())}\n")

    for op, op_rows in groups.items():
        print(f"── {op}  ({len(op_rows)} points) ──────────────────────────")
        c = fit_op(op_rows)
        coeffs[op] = c
        print(f"  a = {c['a']:.6e}   (N log N coefficient, ms)")
        print(f"  b = {c['b']:.6e}   (N linear coefficient, ms)")
        print(f"  c = {c['c']:.4f}         (constant overhead, ms)")
        print(f"  R² = {c['r2']:.6f}")
        print(f"  formula: T(n1,n2) = {c['a']:.4e}*(n1+n2)*log2(n1+n2)"
              f" + {c['b']:.4e}*(n1+n2) + {c['c']:.2f}  [ms]")
        print()

    # JSON output
    out_path = args.out or os.path.join(os.path.dirname(args.csv), "cost_model.json")
    with open(out_path, "w") as f:
        json.dump(coeffs, f, indent=2)
    print(f"Coefficients written to: {out_path}")

    # --- Convenience function for the RPT planner to import inline ----------
    print("\n── Python helper for RPT cost estimation ──────────────────────")
    print("""
import json, math

with open('cost_model.json') as f:
    _COST = json.load(f)

def estimate_semi_join_ms(op: str, n1: int, n2: int) -> float:
    \"\"\"Return predicted wall-clock time (ms) for the named semi-join op.\"\"\"
    c = _COST[op]
    N = n1 + n2
    logN = math.log2(max(N, 2))
    return c['a'] * N * logN + c['b'] * N + c['c']

# Example:
#   estimate_semi_join_ms('semi_join', 5000, 10000)
#   estimate_semi_join_ms('join_agg_semijoin', 5000, 10000)
""")

    if args.plot:
        make_plot(groups, coeffs, args.csv)


if __name__ == "__main__":
    main()
