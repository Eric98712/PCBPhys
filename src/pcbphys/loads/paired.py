"""A single shared unknown capacitor is carried through both revisions."""

from collections import deque

import numpy as np

from .network import RC
from .schema import CapRange


def compare_range(left: RC, right: RC, load: CapRange, *, budget=255):
    """Prove a sampled-peak direction by covering the common interval.

    This checks both the specified frequency samples and the interleaved grid.
    Numerical variation allowances are not bounds on physical modelling error.
    Failure to separate the bands is never interpreted as superiority or a tie.
    """
    if type(budget) is not int or not 1 <= budget <= 4095:
        raise ValueError("Expected a budget of 1 to 4095 interval checks")
    lo, hi = load.min_pf, load.max_pf
    witnesses = {}
    count = 0
    resolved = []
    pending = deque([(lo, hi)])
    undecided = []

    def band(a, b):
        l0, l1 = left.window(a, b)
        r0, r1 = right.window(a, b)
        lower, upper = r0 - l1, r1 - l0
        sign = "lower" if upper < 0 else ("higher" if lower > 0 else None)
        return sign, lower, upper

    def probe(x):
        sign, lower, upper = band(x, x)
        if sign and sign not in witnesses:
            baseline = left.point(x)
            candidate = right.point(x)
            witnesses[sign] = {
                "c_pf": x,
                "direction": sign,
                "baseline": baseline,
                "candidate": candidate,
                "delta_v_per_v": candidate["peak_v_per_v"] - baseline["peak_v_per_v"],
                "delta_window_v_per_v": [lower, upper],
            }

    if all(np.array_equal(getattr(left, k), getattr(right, k)) for k in ("n", "u", "v")):
        pending.clear()
        undecided.append((lo, hi))
    for c in dict.fromkeys([lo, hi, (lo + hi) / 2]):
        probe(c)
    while pending and count < budget and len(witnesses) < 2:
        a, b = pending.popleft()
        count += 1
        sign, lower, upper = band(a, b)
        mid = (a + b) / 2
        if sign:
            resolved.append((sign, lower, upper))
            if sign not in witnesses:
                probe(mid)
            continue
        probe(mid)
        if mid <= a or mid >= b:
            undecided.append((a, b))
        else:
            pending.extend(((a, mid), (mid, b)))

    metrics = None
    if len(witnesses) > 1:
        reasons = ["load_reversal"]
    elif pending or undecided or not resolved:
        reasons = ["load_direction_unresolved"]
    else:
        signs = {item[0] for item in resolved}
        if len(signs) != 1 or signs != witnesses.keys():
            raise ArithmeticError("Inconsistent capacitor interval coverage")
        metrics = {
            "direction": next(iter(signs)),
            "delta_window_v_per_v": [min(x[1] for x in resolved), max(x[2] for x in resolved)],
        }
        reasons = []
    return (
        metrics,
        reasons,
        {
            "checked_intervals": count,
            "budget": budget,
            "resolved_intervals": len(resolved),
            "unresolved_intervals": len(pending) + len(undecided),
            "witnesses": list(witnesses.values()),
        },
    )
