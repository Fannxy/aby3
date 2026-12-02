#!/usr/bin/env python3
"""Fit join() timings in milliseconds, using /root/join_time_models.py's form.

    T(L, R, M) = a * M**b + c + d * (L**e + R**e)

Only split=train rows are fitted. split=test rows remain untouched holdouts.
Uses bounded multistart least squares on relative residuals; no rows are removed.
Requires numpy, scipy; --plot additionally requires matplotlib.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


def cost_model(x, a, b, c, d, e):
    l, r, m = np.asarray(x, dtype=float)
    return a * m**b + c + d * (l**e + r**e)


def estimate_oblivious_join_ms(left_rows, right_rows, output_rows, model_path=None):
    """Estimate a positive-output, one-key/one-payload join.

    Caller must ensure each matched left key occurs a power-of-two number of
    times (including 1): the current align_table uses bool_cipher_div_pow2.
    """
    if min(left_rows, right_rows, output_rows) < 1:
        raise ValueError("This calibration requires positive input and output row counts")
    path = Path(model_path) if model_path else Path(__file__).with_name("oblivious_join_results") / "cost_model.json"
    model = json.loads(path.read_text())["oblivious_join"]
    return float(cost_model([left_rows, right_rows, output_rows], *(model[k] for k in "abcde")))


def metrics(actual, predicted):
    residual = predicted - actual
    relative = np.abs(residual) / actual
    denom = np.sum((actual - np.mean(actual))**2)
    return {
        "n_points": len(actual),
        "r2": float(1 - np.sum(residual**2) / denom) if denom > 0 else None,
        "mape_pct": float(np.mean(relative) * 100),
        "median_ape_pct": float(np.median(relative) * 100),
        "max_ape_pct": float(np.max(relative) * 100),
        "rmse_ms": float(np.sqrt(np.mean(residual**2))),
    }


def fit(x, y):
    # Normalize row counts and time to improve numerical conditioning.
    scale = float(np.median(y))
    xn, yn = x / 1000.0, y / scale
    best = None
    for b in (0.5, 1.0, 1.5):
        for e in (0.5, 1.0, 1.5):
            result = least_squares(
                lambda p: (cost_model(xn, *p) - yn) / yn,
                [0.1, b, 0.5, 0.1, e],
                bounds=([0, 0.05, 0, 0, 0.05], [np.inf, 2, np.inf, np.inf, 2]),
                max_nfev=20000, xtol=1e-12, ftol=1e-12, gtol=1e-12,
            )
            if result.success and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise RuntimeError("No fit converged")
    a, b, c, d, e = best.x
    params = np.array([a * scale / 1000**b, b, c * scale, d * scale / 1000**e, e])
    return params, {"converged": bool(best.success), "message": best.message,
                    "jacobian_rank": int(np.linalg.matrix_rank(best.jac)),
                    "relative_sum_squares": float(2 * best.cost)}


def make_plot(rows, x, y, predicted, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.7))
    for split, color, marker in (("train", "#2176ae", "o"), ("test", "#d55e00", "^")):
        mask = np.array([row["split"] == split for row in rows])
        if not np.any(mask):
            continue
        axes[0].scatter(y[mask], predicted[mask], label=split, c=color, marker=marker, alpha=0.8)
        axes[1].scatter(x[0, mask] + x[1, mask], (predicted[mask]/y[mask]-1)*100,
                        label=split, c=color, marker=marker, alpha=0.8)
    low, high = min(y.min(), predicted.min())*.9, max(y.max(), predicted.max())*1.1
    axes[0].plot([low, high], [low, high], "k--", linewidth=1)
    axes[0].set(xscale="log", yscale="log", xlabel="Measured (ms)", ylabel="Predicted (ms)", title="Measured vs predicted")
    axes[1].axhline(0, color="black", linestyle="--", linewidth=1)
    axes[1].set(xscale="log", xlabel="L + R (rows)", ylabel="Prediction error (%)", title="Residuals")
    select = np.flatnonzero((x[0] == 1024) & (x[1] == 1024))
    select = select[np.argsort(x[2, select])]
    axes[2].plot(x[2, select], y[select], "o-", label="measured", color="#2176ae")
    axes[2].plot(x[2, select], predicted[select], "s--", label="model", color="#d55e00")
    axes[2].set(xscale="log", xlabel="Output M (rows)", ylabel="Time (ms)", title="Output sweep: L = R = 1,024")
    for ax in axes:
        ax.grid(alpha=.2)
        ax.legend()
    fig.suptitle("ABY3 oblivious join: one key + one payload per input", fontsize=13)
    fig.tight_layout()
    fig.savefig(out, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    with args.csv.open() as f:
        rows = list(csv.DictReader(f))
    if not rows or any(row["verified"] != "1" for row in rows):
        raise ValueError("Input must contain only verified benchmark measurements")
    if any(row["op"] != "oblivious_join" or row["key_cols"] != "1" or row["other_cols"] != "1"
           or row["split"] not in ("train", "test") for row in rows):
        raise ValueError("Mixed operators, column counts, or unknown train/test split")
    if len({row["case_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate case IDs")
    x = np.array([[float(row[key]) for row in rows] for key in ("n1", "n2", "output_rows")])
    y = np.array([float(row["elapsed_ms"]) for row in rows])
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or np.any(x < 1) or np.any(y <= 0):
        raise ValueError("Rows and times must be finite and positive")
    train = np.array([row["split"] == "train" for row in rows])
    if np.sum(train) < 10:
        raise ValueError("Need at least 10 training points for this 5-parameter model")
    params, diagnostics = fit(x[:, train], y[train])
    predicted = cost_model(x, *params)
    model = {key: float(value) for key, value in zip("abcde", params)}
    model.update(formula="T_ms = a*M^b + c + d*(L^e + R^e)", unit="ms",
                 variables={"L": "left input rows", "R": "right input rows", "M": "actual join output rows"},
                 key_cols=1, other_cols_per_side=1,
                 required_left_key_multiplicity="power_of_two_for_each_matched_key",
                 aggregation="mean of per-iteration maximum across three parties",
                 fit_method="bounded multistart relative least squares; train split only; no outlier deletion",
                 exponent_bounds=[0.05, 2.0], diagnostics=diagnostics,
                 training=metrics(y[train], predicted[train]),
                 holdout=metrics(y[~train], predicted[~train]) if np.any(~train) else None,
                 measured_range={key: [int(value.min()), int(value.max())]
                                 for key, value in zip(("L", "R", "M"), x)},
                 limitations=["Calibrated only for the recorded hardware/network and this operator version",
                              "Single integer key and one integer payload column per side",
                              "Each matched left key must occur a power-of-two number of times (1 included): align_table uses bool_cipher_div_pow2; non-power-of-two case failed correctness",
                              "Balanced synthetic key frequencies; arbitrary skew not calibrated",
                              "Positive input and output cardinalities only; no empty-join prediction",
                              "Extrapolation outside the sampled cases is unvalidated"],
                 timing_csv_sha256=hashlib.sha256(args.csv.read_bytes()).hexdigest())
    model["r2"] = model["training"]["r2"]
    environment = args.csv.with_name("environment.json")
    document = {"oblivious_join": model}
    if environment.exists():
        document["environment"] = json.loads(environment.read_text())
        if "coverage" in document["environment"]:
            document["coverage"] = document["environment"]["coverage"]
        if document["environment"].get("dataset_kind") == "baseline_plus_reference":
            model["limitations"][3] = "Synthetic inputs include balanced domains and exact-cardinality groups; original reference plaintext distributions were not supplied"
    out = args.out or args.csv.with_name("cost_model.json")
    out.write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")
    with args.csv.with_name("predictions.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]) + ["predicted_ms", "ape_pct"])
        writer.writeheader()
        for row, actual, pred in zip(rows, y, predicted):
            writer.writerow(dict(row, predicted_ms=float(pred), ape_pct=float(abs(pred/actual-1)*100)))
    a, b, c, d, e = params
    print(f"T_ms = {a:.10g} * M^{b:.10g} + {c:.10g} + {d:.10g} * (L^{e:.10g} + R^{e:.10g})")
    print(json.dumps({"training": model["training"], "holdout": model["holdout"]}, indent=2))
    print(f"Saved {out}")
    relative_sd = np.array([float(row["stddev_ms"]) / float(row["elapsed_ms"])
                            for row in rows if int(row["repeat"]) > 1])
    worst = int(np.argmax(np.abs(predicted/y-1)))
    report = [
        "ABY3 oblivious join cost model (milliseconds)",
        f"T_ms = {a:.12g} * M^{b:.12g} + {c:.12g} + {d:.12g} * (L^{e:.12g} + R^{e:.12g})",
        "L/R: input row counts. M: actual output rows.",
        f"Cases: {len(rows)}; repeats per case: {sorted({int(row['repeat']) for row in rows})}",
        "Training: " + json.dumps(model["training"]),
        "Held-out validation: " + json.dumps(model["holdout"]),
        f"Within-case variation available for {len(relative_sd)} repeated points; single-run variance is unknown.",
        f"Median within-case CV (repeated points): {np.median(relative_sd)*100:.4f}%" if len(relative_sd) else "No repeated points",
        f"Maximum within-case CV (repeated points): {np.max(relative_sd)*100:.4f}%" if len(relative_sd) else "",
        f"Largest point error: {rows[worst]['case_id']} ({abs(predicted[worst]/y[worst]-1)*100:.4f}%)",
        "Measured range: " + json.dumps(model["measured_range"]),
        "", "Applicability:", *["- " + item for item in model["limitations"]],
        "", "See README.txt for reproduction commands and environment.json for the test environment.",
    ]
    args.csv.with_name("report.txt").write_text("\n".join(report) + "\n")
    if args.plot:
        make_plot(rows, x, y, predicted, args.csv.with_name("cost_model.png"))


if __name__ == "__main__":
    main()
