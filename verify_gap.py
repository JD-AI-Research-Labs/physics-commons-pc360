"""Finite-temperature two-level preparation with amplitude and slew limits.

Time is in bare thermal relaxation units, gap in inverse-temperature units.
The grid calculation bounds all continuous controls below and constructs an
upper bound from feasible grid paths, up to standard floating-point roundoff.
"""

import math

BASE = math.log(99.0)
GAIN = math.log(2.0)
SLEW = GAIN
END = 4.0
INITIAL = 2.0 / 100 - 1.0 / 100**2


def rates(bath, gap):
    q = 1.0 / (1.0 + math.exp(gap))
    total = 1.0 if bath == "A" else math.exp(BASE - gap)
    return total * q, total * (1.0 - q)


def cap(time):
    return BASE + min(GAIN, SLEW * time, SLEW * (END - time))


def free_gap(time):
    # y=1/q, y-log y = (y0-log y0) + K t/2.
    rhs = 100.0 - math.log(100.0) + 99.0 * time / 2.0
    y = 100.0 + 50.0 * time
    for _ in range(5):
        y -= (y - math.log(y) - rhs) / (1.0 - 1.0 / y)
    return math.log(y - 1.0)


def protocol(name, time):
    if name == "off":
        return BASE
    if name == "A":
        return cap(time)
    return min(free_gap(time), cap(time))


def propagate(population, up, down, duration):
    rate = up + down
    return population + (up / rate - population) * (-math.expm1(-rate * duration))


def direct(bath, control, steps):
    duration = END / steps
    p = INITIAL
    for j in range(steps):
        x = protocol(control, (j + 0.5) * duration)
        p = propagate(p, *rates(bath, x), duration)
    return p


def brackets(bath, n):
    dt = 1.0 / n
    # Lower table: arbitrary Lipschitz paths whose mesh-point gaps fall in bin
    # [j,j+1], measured in grid spacings. Upper table: feasible straight links.
    bounds = {0: (INITIAL, INITIAL)}
    for step in range(4 * n):
        next_bounds = {}
        for i, (p_lower, p_upper) in bounds.items():
            for j in (i - 1, i, i + 1):
                if abs(j) > n or abs(j) > 4 * n - step - 1:
                    continue
                low = max(-n, max(i, j) - 1)
                high = min(n, min(i, j) + 2)
                up_low, down_high_candidate = rates(bath, BASE + high * GAIN / n)
                down_low_candidate = rates(bath, BASE + low * GAIN / n)[1]
                lower = propagate(p_lower, up_low,
                                  max(down_high_candidate, down_low_candidate), dt)
                # For the feasible interpolation x is between its two nodes.
                x1, x2 = (BASE + k * GAIN / n for k in sorted((i, j)))
                up_high, down_at_x1 = rates(bath, x1)
                down_at_x2 = rates(bath, x2)[1]
                upper = propagate(p_upper, up_high, min(down_at_x1, down_at_x2), dt)
                previous = next_bounds.get(j, (math.inf, math.inf))
                next_bounds[j] = min(lower, previous[0]), min(upper, previous[1])
        bounds = next_bounds
    return bounds[0]


def thermal_contact():
    # Separate example: target initially in the ambient Gibbs state.
    slew, gain, q0 = 4.0, math.log(4.0), 0.01
    q_top = 1.0 / (1.0 + math.exp(BASE + gain))
    assert q0 * math.exp(-gain / slew) > 2 * q_top - q_top**2

    def threshold_margin(time):
        p = q0
        dt = time / 2048
        for j in range(2048):
            x = BASE + slew * (j + 0.5) * dt
            p = propagate(p, *rates("B", x), dt)
        q = 1.0 / (1.0 + math.exp(BASE + slew * time))
        return 2 * q - q**2 - p

    lo, hi = 0.0, gain / slew
    assert threshold_margin(lo) > 0 and threshold_margin(hi) < 0
    for _ in range(40):
        mid = (lo + hi) / 2
        if threshold_margin(mid) > 0:
            lo = mid
        else:
            hi = mid
    print(f"Ambient Gibbs example: slew-to-interior switch at t={hi:.8f},"
          f" fastest upper-gap arrival t={gain / slew:.8f}")


def check():
    q1 = 1.0 / 199
    plateau = 2 / 99 * (1 / q1 + math.log(q1) - 100 + math.log(100))
    assert 1.0 < plateau < 3.0
    print(f"q0=0.01; p0={INITIAL:.7f}; dimensionless final time={END:.1f}")
    print(f"First upper-gap contacts A=1 and B={plateau:.9f}; both ramp down at t=3")
    for bath in ("A", "B"):
        print(f"Bath {bath}")
        values = {control: direct(bath, control, 65536) for control in ("A", "B", "off")}
        assert abs(values[bath] - direct(bath, bath, 32768)) < 3e-11
        assert values[bath] < values["B" if bath == "A" else "A"] < values["off"]
        for control, value in values.items():
            print(f"  {control:>3} protocol: final excited population {value:.10f}")
        previous_width = math.inf
        for n in (16, 32, 64):
            lower, upper = brackets(bath, n)
            assert lower <= values[bath] <= upper
            assert upper - lower < previous_width
            previous_width = upper - lower
            print(f"  {4*n:3} time steps: independent lower/upper {lower:.9f}, {upper:.9f}")
    thermal_contact()
    for gap in (BASE - GAIN, BASE, BASE + GAIN):
        for bath in ("A", "B"):
            up, down = rates(bath, gap)
            assert abs(up / down - math.exp(-gap)) < 1e-14


if __name__ == "__main__":
    check()
