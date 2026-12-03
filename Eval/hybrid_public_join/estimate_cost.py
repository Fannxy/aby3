#!/usr/bin/env python3
"""Zero-dependency runtime estimator for PublicJoin, PublicSemiJoin, HybridJoin, HybridSemiJoin."""
import argparse
import json
import math
from pathlib import Path

DEFAULT_MODEL_PATH = Path(__file__).resolve().parent / 'results_20261203' / 'cost_model' / 'cost_model.json'


def eval_features(L: float, R: float, M: float):
    N = L + R
    TL = max(L + M, 1.0)
    TR = max(R + M, 1.0)
    M_safe = max(M, 1.0)
    return dict(
        intercept=1.0,
        N=N,
        L=L,
        R=R,
        M=M,
        logN=math.log2(max(N, 1.0)),
        NlogN=N * math.log2(max(N, 1.0)),
        LlogL=L * math.log2(max(L, 1.0)),
        RlogR=R * math.log2(max(R, 1.0)),
        MlogM=M * math.log2(M_safe),
        log_TL_TR=math.log2(TL) + math.log2(TR),
        TL_logTL=TL * math.log2(TL),
        TR_logTR=TR * math.log2(TR),
        Tsum_log=TL * math.log2(TL) + TR * math.log2(TR),
        log_TL=math.log2(TL),
    )


def estimate_ms(op: str, L: int, R: int, M: int, model_path: Path = DEFAULT_MODEL_PATH) -> float:
    doc = json.loads(Path(model_path).read_text())
    model = doc['models'].get(op) or doc.get('supplementary_models', {}).get(op)
    if model is None:
        raise ValueError(f'Unknown operator in cost_model.json: {op}')
    feats = eval_features(float(L), float(R), float(M))
    return sum(coef * feats[name] for name, coef in model['parameters'].items())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model', type=Path, default=DEFAULT_MODEL_PATH)
    parser.add_argument('--op', required=True)
    parser.add_argument('--L', type=int, required=True)
    parser.add_argument('--R', type=int, required=True)
    parser.add_argument('--M', type=int, required=True)
    args = parser.parse_args()
    ms = estimate_ms(args.op, args.L, args.R, args.M, args.model)
    print(f'{ms:.4f} ms ({ms / 1000.0:.6f} s)')


if __name__ == '__main__':
    main()
