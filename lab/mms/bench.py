"""MMS order-of-accuracy study of the 1D solvers (docs/VV_REPORT.md section 6 item 4).

The manufactured cases and the solver wrappers are those of tests/test_mms_1d.py.
Run from the repository root: PYTHONPATH=. uv run python lab/mms/bench.py
"""

from functools import partial

import numpy as np

from tests.test_mms_1d import (
    CELLS,
    V_T,
    dd_case,
    errors,
    orders,
    poisson_case,
    solve_batched,
    solve_devsim,
)

SOLVERS = {"batched": solve_batched, "devsim": solve_devsim}


def show(title, err):
    print(f"\n{title}\n  cells   err psi/V_t   err n       err p      order psi, n, p")
    for i, (m, e) in enumerate(zip(CELLS, err)):
        o = "" if i == 0 else "  ".join(f"{v:.3f}" for v in orders(err)[i - 1])
        print(f"  {m:5d}   " + "   ".join(f"{v:.3e}" for v in e) + f"   {o}")


def broken(make_case, field, factor):
    """The case with one manufactured input scaled: the solver must miss the solution."""

    def make(x):
        case = make_case(x)
        setattr(case, field, getattr(case, field) * factor)
        return case

    return make


if __name__ == "__main__":
    for name, solve in SOLVERS.items():
        show(f"Poisson, {name}", errors(poisson_case, solve))
        show(f"DD 0.5 V, {name}", errors(dd_case, solve))

    print("\nDD order against the drift per cell (batched)")
    for V in (0.5, 5.0, 20.0):
        show(
            f"V = {V} V: {V / CELLS[0] / V_T:.2f} -> {V / CELLS[-1] / V_T:.2f} V_t per cell",
            errors(partial(dd_case, V_cathode=V), solve_batched),
        )

    ref = errors(dd_case, solve_batched)
    tight = errors(dd_case, partial(solve_batched, tol=1e-11))
    print(
        f"\nDD errors, tol 1e-10 vs 1e-11: max rel. change {np.abs(tight / ref - 1).max():.1e}"
    )

    show(
        "Negative control: Poisson doping x 1.01",
        errors(broken(poisson_case, "donors", 1.01), solve_batched),
    )
    show(
        "Negative control: DD source x 1.01",
        errors(broken(dd_case, "G", 1.01), solve_batched),
    )
