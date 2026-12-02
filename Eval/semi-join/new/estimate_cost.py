"""Standard-library-only prediction API for the measured semi-join implementation."""
import json
import math
from pathlib import Path

DEFAULT_MODEL = Path(__file__).resolve().parent/'cost_model/cost_model.json'


def estimate_ms(operator, left_rows, right_rows, right_other_cols=2,
                *, model_path=None, allow_extrapolation=False):
    """Predict milliseconds for one key and one left payload column.

    Only right payload widths 1 and 2 were measured. The default checks the
    measured per-width L/R/N bounds, not a guarantee of accuracy everywhere in
    that box. Set allow_extrapolation=True explicitly for unvalidated sizes.
    augment_table is already included in semi_join; do not add the predictions.
    """
    if operator not in ('semi_join','augment_table'):
        raise ValueError('operator must be semi_join or augment_table')
    if isinstance(right_other_cols,bool) or right_other_cols not in (1,2):
        raise ValueError('Only one left payload and one/two right payload columns are calibrated')
    values = []
    for value in (left_rows,right_rows):
        if isinstance(value,bool):raise ValueError('L/R must be positive integers')
        value = float(value)
        if not math.isfinite(value) or value < 1 or not value.is_integer():
            raise ValueError('L/R must be finite positive integers')
        values.append(value)
    left,right = values
    n = left+right
    if not math.isfinite(n):raise ValueError('L+R is not finite')
    document = json.loads(Path(model_path or DEFAULT_MODEL).read_text())
    model = document['models'][operator]
    if model['unit'] != 'ms':raise ValueError('Unexpected model time unit')
    bounds = model['domain']['by_right_other_cols'][str(int(right_other_cols))]
    if not allow_extrapolation:
        for name,value in [('L',left),('R',right),('N',n)]:
            if not bounds[name][0] <= value <= bounds[name][1]:
                raise ValueError(f'{name} outside measured bounds {bounds[name]}; extrapolation is unvalidated')
    log_n = math.log2(n)
    delta_width = right_other_cols-1
    features = {'intercept':1.,'logN':log_n,'N':n,'NlogN':n*log_n,
                'delta_width_N':delta_width*n,'delta_width_logN':delta_width*log_n,'L':left}
    prediction = sum(coefficient*features[name] for name,coefficient in model['parameters'].items())
    if not math.isfinite(prediction) or prediction < 0:
        raise ValueError('Prediction overflowed or is invalid')
    return prediction


def estimate_semi_join_ms(left_rows,right_rows,right_other_cols=2,**kwargs):
    return estimate_ms('semi_join',left_rows,right_rows,right_other_cols,**kwargs)


def estimate_augment_table_ms(left_rows,right_rows,right_other_cols=2,**kwargs):
    return estimate_ms('augment_table',left_rows,right_rows,right_other_cols,**kwargs)
