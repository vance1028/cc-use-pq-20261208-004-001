#!/usr/bin/env python3
"""Independent fully-mixed reference for the tank retain/reverse scenario.

This is a separate, minimal implementation of the small compartment network
used by fixtures/tank.plan and tests/tanks.cpp.  It integrates the physical
balances with fixed-step classical RK4 using only the Python standard library;
it does not import or inspect the C++ solver.

Compartment model (the fixture's link pipe is a single perfectly mixed cell):

  near node : zero-volume junction; the supply feeds the link upstream boundary
              at concentration Cf during the retain phase.
  link      : one well-mixed cell, volume Vl, concentration cl.
  far node  : the accumulation cylinder, volume V and concentration C.
  near_draw : outlet at near; during delivery it receives the reversed link
              effluent at mass rate Qr * cl.

Phases (microseconds):
  retain  D1 = 1_000_000 : link flow +2000 mL/s near -> far, feed Cf = 2 mg/L,
                           far_draw closed, cylinder fills 5 L -> 7 L.
  hold    D2 =   200_000 : all flows zero; state frozen.
  deliver D3 = 1_000_000 : link flow -1500 mL/s far -> near, no supplies,
                           near_draw takes 1500 mL/s; cylinder drains 7 -> 5.5 L.

Usage:
  python3 tools/tank_reference.py                 # print reference values
  python3 tools/tank_reference.py --check OUTDIR   # compare a CLI output bundle
"""

import csv
import math
import sys
from pathlib import Path

US_PER_S = 1_000_000.0
ML_PER_L = 1000.0

# Canonical scenario, kept in lock-step with fixtures/tank.plan.
SCENARIO = dict(
    d1=1_000_000, d3=1_000_000,
    qf=2000.0, cf=2.0, qr=1500.0,
    link_volume=1.0, capacity=30.0,
    v0=5.0, c0=8.0, link_initial=0.0,
)


def rk4_integrate(duration_us, state, deriv, dt_us):
    """Advance a state tuple with classical RK4; duration and dt in us."""
    n = max(1, int(round(duration_us / dt_us)))
    h = duration_us / n / US_PER_S  # seconds

    def add(a, b, scale):
        return tuple(x + scale * y for x, y in zip(a, b))

    for _ in range(n):
        k1 = deriv(state)
        k2 = deriv(add(state, k1, 0.5 * h))
        k3 = deriv(add(state, k2, 0.5 * h))
        k4 = deriv(add(state, k3, h))
        state = tuple(
            state[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            for i in range(len(state))
        )
    return state


def reference(dt_us=2000.0, scenario=SCENARIO):
    qf = scenario["qf"] / ML_PER_L  # L/s
    qr = scenario["qr"] / ML_PER_L
    vl = scenario["link_volume"]

    # State: (link concentration cl [mg/L], tank volume V [L],
    #         tank concentration C [mg/L], delivered mass M [mg]).
    state = (scenario["link_initial"], scenario["v0"], scenario["c0"], 0.0)

    def retain_deriv(s):
        cl, v, c, _m = s
        return (
            qf / vl * (scenario["cf"] - cl),  # link CSTR
            qf,                               # tank volume fills
            qf * (cl - c) / v,               # well-mixed tank concentration
            0.0,
        )

    state = rk4_integrate(scenario["d1"], state, retain_deriv, dt_us)
    retain_cl, retain_v, retain_c, _ = state

    def deliver_deriv(s):
        cl, _v, c, m = s
        return (
            qr / vl * (c - cl),  # reversed link fed by tank assay
            -qr,                 # tank drains
            0.0,                 # drain-only well-mixed tank keeps C
            qr * cl,             # mass to near_draw
        )

    state = rk4_integrate(scenario["d3"], state, deliver_deriv, dt_us)
    _cl, v_final, c_final, delivered_mass = state
    delivered_volume = qr * scenario["d3"] / US_PER_S
    return dict(
        dt_us=dt_us,
        retain_link_c=retain_cl,
        retain_tank_v=retain_v,
        retain_tank_c=retain_c,
        final_tank_v=v_final,
        final_tank_c=c_final,
        receipt_volume=delivered_volume,
        receipt_mass=delivered_mass,
        receipt_assay=delivered_mass / delivered_volume,
    )


def read_row(path, key_column, key_value):
    with Path(path).open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row[key_column] == key_value:
                return row
    raise SystemExit(f"reference check: row {key_value!r} not found in {path}")


def check_output(outdir):
    out = Path(outdir)
    ref = reference()
    receipt = read_row(out / "receipts.csv", "receipt", "old_batch")
    tanks = read_row(out / "tanks.csv", "period", "deliver")
    solver_assay = float(receipt["assay_mg_per_L"])
    solver_volume = float(receipt["volume_L"])
    tank_v = float(tanks["after_volume_L"])
    tank_c = float(tanks["after_mg"]) / tank_v

    checks = [
        ("receipt volume L", solver_volume, ref["receipt_volume"], 1e-9),
        ("receipt assay mg/L", solver_assay, ref["receipt_assay"], 0.01),
        ("final tank volume L", tank_v, ref["final_tank_v"], 1e-6),
        ("final tank assay mg/L", tank_c, ref["final_tank_c"], 0.005),
    ]
    failed = False
    print(f"independent RK4 reference (dt={ref['dt_us']:.0f} us):")
    for name, got, expected, tol in checks:
        err = abs(got - expected)
        ok = err <= tol
        failed |= not ok
        print(f"  {'OK ' if ok else 'BAD'} {name:24s} solver={got:.10f} "
              f"reference={expected:.10f} error={err:.3e} tol={tol:g}")
    if failed:
        raise SystemExit("tank output does not match the independent reference")
    print("tank output matches the independent fully-mixed reference")


def main(argv):
    if len(argv) == 3 and argv[1] == "--check":
        check_output(argv[2])
        return 0
    if len(argv) == 2 and argv[1] == "--converge":
        for dt in (20000.0, 10000.0, 2000.0, 500.0):
            r = reference(dt)
            print(f"dt_us={dt:8.0f} receipt_assay={r['receipt_assay']:.12f} "
                  f"tank_c={r['final_tank_c']:.12f} receipt_mass={r['receipt_mass']:.12f}")
        return 0
    if len(argv) == 1:
        r = reference()
        for key, value in r.items():
            if isinstance(value, float):
                print(f"{key:20s} {value:.12f}")
            else:
                print(f"{key:20s} {value}")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
