"""Reproduce the 4/3 tables and check the finite constant comparisons.

Usage: python3 reproduce_43.py {constants,energy,intervals,all}
Only the interval scan requires a C++17 compiler (set CXX if needed).
The interval scan visits all 2^29 survivors in its largest row.
"""

import argparse
from fractions import Fraction as F
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def log_bounds(value):
    """Rational bounds for log(value) using 32 terms of the atanh series."""
    def unit_bounds(x):
        z = (x - 1) / (x + 1)
        partial = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(32))
        tail = 2 * z**65 / (65 * (1 - z*z))
        return partial, partial + tail

    x = F(value)
    if x <= 0:
        raise ValueError("logarithm requires a positive argument")
    if x < 1:
        lo, hi = log_bounds(1 / x)
        return -hi, -lo
    exponent = 0
    while x >= 2:
        x /= 2
        exponent += 1
    lo, hi = unit_bounds(x)
    lo2, hi2 = unit_bounds(F(2))
    return lo + exponent * lo2, hi + exponent * hi2


def ceil(value):
    return -(-value.numerator // value.denominator)


def verify_proposition():
    rho = F("0.901")
    poly = lambda x: 8*x**3 - 4*x*x - 4*x + 1
    assert poly(F("0.7")) < 0 < poly(rho)
    assert 24*F("0.7")**2 - 8*F("0.7") - 4 > 0
    assert 2**100000 < 3**63093
    for B, count, lam, log_bound in [
        (F("0.7926"), 24, F("1.61043"), F("0.4338")),
        (F("0.8"), 44, F("1.111"), F("0.096")),
    ]:
        assert 4**B.numerator > 3**B.denominator
        assert 1/lam + 12*rho**count/lam**2 <= 1
        assert lam.numerator**log_bound.denominator < (
            3**log_bound.numerator * lam.denominator**log_bound.denominator
        )
        if count == 24:
            chi = 1/(1-B)
            endpoint_factor = chi**count * (3-B + 3/(chi-1))
            theta = 1/endpoint_factor
            eta = theta/(1-theta)
            assert eta/(1+eta) == theta
            # Replace the two affine constants in the iterated bound by
            # their multiples of d, valid for every integer d >= 1.
            exact_slope = chi**count * (2-B)
            exact_constant = chi**count + 3*(chi**count-1)/(chi-1)
            assert exact_slope + exact_constant <= endpoint_factor
            assert eta*(1-F("0.63093")-B*log_bound) > F("3.38e-19")
            # Check the endpoint inequalities with all ceilings for a
            # full period of d modulo the denominator of B.
            for d in range(1, B.denominator + 1):
                h = ceil(B*d) + 2
                start = max(1, d+1-h)
                assert start+h > d and start+d <= (2-B)*d+1
                assert start+h+d <= chi*(start+d)+3
                assert (start+B*d)/(1-B)+1+d <= chi*(start+d)+3
        else:
            eta = F("0.0281")
            slope = (1+(count-1)*B)*eta
            assert slope == F("0.99474")
            assert (1-slope)*10**4 > count
            assert eta*10**4 >= 2 and (1-eta)*10**4 >= 1
            assert eta*(1-F("0.63093")-B*log_bound) > F("0.0082")
    print("Selected-block proposition: exact parameter and placement checks passed.")


def verify_extension():
    lower = lambda x: log_bounds(x)[0]
    upper = lambda x: log_bounds(x)[1]
    R, B, M, T, m = 10**9, 10**5, 8, 10**10, 10**11
    xi, eps = F(1, 16), F(1, 100)
    assert (M-xi)*lower(F(4, 3)) - (1+xi)*upper(4) > F(1, 2)
    assert M*upper(12) < 25 and 25+upper(2) < 100*lower(2)
    assert 2*(R+1)/F(T) < F(1, 2)
    log_inv_c1 = upper((R+1)/xi) + R*upper(T)
    log_inv_d = log_inv_c1 + upper(T)
    assert log_inv_d < 3*10**10 and m*lower(M) > upper(100)+log_inv_c1
    grid = 2000*R
    assert grid % 200 == 0 and grid*eps > 4*R*3
    log_grid = 3*R*upper(grid*(R+1)+1)
    log_cover = (
        9*upper(10)+2*R*upper(2)+14*upper(R)+3*upper(2/eps)
        + upper(upper(12*R/eps))+upper(2*upper(6*R)/eps)
    )
    assert log_grid < 2*10**11 and log_cover < 10**10
    assert 200*R*upper(R) < 5*10**12
    assert log_grid+log_cover+upper(m)+3*upper(R) < 10**12
    assert F(R, 20)-F(1, 10) > 99*B+1
    assert 8 > 1/(1-upper(3)/lower(4))+3
    assert 8*upper(4)/lower(3)*(1+2*(4+3)**2) < 2000
    assert lower(F(6, 5))/6 > F(1, 100)
    assert lower(F(4, 3)) > F(1, 4)
    assert 2*F(1, 100)*(3+8)/(1-F(1, 100)) < 1
    assert F(1, 100)*B/4 >= 64
    print("Explicit extension rate: finite logarithmic bounds checked using rationals.")


def rounded(value, places=4):
    """Round a nonnegative rational to a fixed number of decimal places."""
    scale = 10**places
    integer, tail = divmod(round(value * scale), scale)
    return f"{integer}.{tail:0{places}d}"


def energy_table():
    print("k  D  minimizing f   minimum   E_k(1)")
    for k in (24, 36, 48, 60):
        D = k//6
        modulus = 3**k
        powers = [3**j for j in range(1, k+1)]
        factors = [
            (q, pow(4, -(k+1-j), q), (modulus//q)**2)
            for j, q in enumerate(powers, 1)
        ]
        best = None
        for f in range(1, 3**D+1):
            energy = 0
            for q, multiplier, denominator_scale in factors:
                residue = (f*multiplier) % q
                energy += min(residue, q-residue)**2 * denominator_scale
            if f == 1:
                first = energy
            if best is None or energy < best[0]:
                best = energy, f
        minimum, frequency = best
        print(k, D, frequency, rounded(F(minimum, modulus**2)),
              rounded(F(first, modulus**2)))


def interval_table():
    source = Path(__file__).with_name("scan_43_survival_intervals.cpp")
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    rows = [(12, 3), (16, 4), (18, 4), (16, 9), (18, 10), (19, 10)]
    print("n  ell  minimum count  maximum count  minimum ratio  maximum ratio")
    with tempfile.TemporaryDirectory() as build:
        scanner = str(Path(build) / "scan")
        subprocess.run([*compiler, "-O3", "-std=c++17", str(source), "-o", scanner],
                       check=True)
        for n, ell in rows:
            depth = n+ell
            row = subprocess.check_output(
                [scanner, "scan", str(depth), str(n), "5"], text=True
            )
            reported_depth, reported_n, _, _, low, _, high, _ = map(int, row.split())
            assert (reported_depth, reported_n) == (depth, n)
            mean = F(2**depth, 3**ell)
            print(n, ell, low, high, rounded(low/mean), rounded(high/mean),
                  flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=("constants", "energy", "intervals", "all"))
    args = parser.parse_args()
    if args.check in ("constants", "all"):
        verify_proposition()
        verify_extension()
    if args.check in ("energy", "all"):
        energy_table()
    if args.check in ("intervals", "all"):
        interval_table()
