"""Preflight the left multiplicities used by bool_cipher_div_pow2."""


def is_power_of_two(n):
    return n > 0 and n & (n - 1) == 0


def require_power_of_two(case):
    if case.get('groups'):
        counts = {int(group.split(':')[0]) for group in case['groups'].split(';')}
    else:
        n1, n2, domain, matches = (int(case[k]) for k in ('n1', 'n2', 'domain', 'match_keys'))
        if domain <= 0:
            raise ValueError('domain must be positive')
        matched = min(matches, domain, n1, n2)
        base, remainder = divmod(n1, domain)
        counts = set()
        if min(matched, remainder) > 0:
            counts.add(base + 1)
        if matched > remainder:
            counts.add(base)
    invalid = sorted(n for n in counts if not is_power_of_two(n))
    if invalid:
        raise ValueError(f"{case['case_id']}: matching left-key counts {invalid} are not powers of two")
