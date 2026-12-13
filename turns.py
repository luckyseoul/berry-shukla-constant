"""turns.py -- enclosures of the first three turn times at rest, for "The Berry-Shukla connection
constant at rest and its two zeros", section 4.

Standard library only; uses the interval arithmetic and Taylor steps of certify.py (loaded from this
script's own folder).  Run:  python3 -I turns.py

Method.  2 theta = (z + u)^2 + z^-2 - v^2 with v = 0 is strictly increasing in s = log t.  The flow is
integrated exactly as in certify.py (steps 1/16 in t on [0, 1], then 1/24, 1/8, 1/4 in s).  When the
enclosure of 2 theta - 4 pi n changes sign over a step of length 1/4, bisection over the points of
2^-28 Z in that step (each point reached by one Taylor step of exact dyadic length from the start of
the step) finds a with 2 theta(a) - 4 pi n < 0 < 2 theta(a + 2^-28) - 4 pi n, both signs certified.
Then t_n = e^{s_n} with a < s_n < a + 2^-28.

pi = 16 arctan(1/5) - 4 arctan(1/239), each arctangent summed through degree 75 and 23 respectively,
with the alternating-series remainder (at most the next term, same sign) added to the interval.
e^s = (e^{s/512})^{512}: the series through degree 64 at y = s/512, 0 <= y <= 1, whose tail lies in
[0, (2/65) y^64/64!], then nine squarings.
"""
import os
import sys
import importlib.util
from fractions import Fraction

_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('certify', os.path.join(_here, 'certify.py'))
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)
I, ONE, step = C.I, C.ONE, C.step

GRID = 28


def arctan_inv(m, degree):
    """arctan(1/m) through x^degree (degree odd), plus alternating remainder."""
    x = I.of(Fraction(1, m))
    x2 = x * x
    term = x
    s = I(0)
    k = 1
    sign = 1
    while k <= degree:
        s = s + term / k if sign > 0 else s - term / k
        term = term * x2
        k += 2
        sign = -sign
    nxt = term / k                     # first omitted term, sign = `sign`
    return I(s.lo, s.hi + nxt.hi) if sign > 0 else I(s.lo - nxt.hi, s.hi)


PI = arctan_inv(5, 75) * 16 - arctan_inv(239, 23) * 4


def exp_interval(s):
    """e^s for an interval s with 0 <= s <= 512."""
    y = s / 512
    assert y.lo >= 0 and y.hi <= ONE
    total = I(ONE)
    term = I(ONE)
    for k in range(1, 65):
        term = term * y / k
        total = total + term
    tail = term * 2 / 65                # (2/65) y^64 / 64!
    total = I(total.lo, total.hi + tail.hi)
    for _ in range(9):
        total = total * total
    return total


def two_theta(z, u):
    return (z + u) * (z + u) + 1 / (z * z)


def sign_at(z, u, target):
    g = two_theta(z, u) - target
    if g.hi < 0:
        return -1
    if g.lo > 0:
        return 1
    return 0


def sci(f, digits):
    """Scientific notation of a positive Fraction, truncated toward zero (lower) or rounded up (upper)."""
    e = 0
    p = f.numerator
    q = f.denominator
    e = len(str(p // q)) - 1 if p >= q else -len(str(q // p))
    while Fraction(10) ** e > f:
        e -= 1
    while Fraction(10) ** (e + 1) <= f:
        e += 1
    m = f / Fraction(10) ** e
    return m, e


def outward(lo, hi, digits):
    """Common-exponent decimal bounds lo' <= lo, hi' >= hi with `digits` decimals in the mantissa."""
    _, e = sci(hi, digits)
    scale = Fraction(10) ** e
    k = 10 ** digits
    L = (lo / scale * k).__floor__()
    H = -((-(hi / scale * k)).__floor__())
    return f'({L / k:.{digits}f}, {H / k:.{digits}f}) x 10^{e}', Fraction(L, k) * scale, Fraction(H, k) * scale


def main():
    N = 24
    targets = [PI * (4 * n) for n in (1, 2, 3)]
    found = []
    state = {}

    def record(s, z, u):
        n = len(found)
        sg = sign_at(z, u, targets[n])
        if sg == 0:
            raise RuntimeError(f'sign undetermined at grid point s = {s}')
        if sg > 0:
            s0, z0, u0 = state['prev']
            lo_k = s0 * 2 ** GRID
            hi_k = s * 2 ** GRID
            assert lo_k.denominator == 1 and hi_k.denominator == 1
            lo_k, hi_k = int(lo_k), int(hi_k)          # sign(lo_k) < 0 < sign(hi_k)
            while hi_k - lo_k > 1:
                m = (lo_k + hi_k) // 2
                zm, um = step(z0, u0, I.of(Fraction(m, 2 ** GRID) - s0), N, 's')
                sm = sign_at(zm, um, targets[n])
                if sm == 0:
                    raise RuntimeError('sign undetermined inside step')
                if sm < 0:
                    lo_k = m
                else:
                    hi_k = m
            a = Fraction(lo_k, 2 ** GRID)
            # certify both ends afresh from the start of the step
            za, ua = step(z0, u0, I.of(a - s0), N, 's') if a > s0 else (z0, u0)
            zb, ub = step(z0, u0, I.of(a + Fraction(1, 2 ** GRID) - s0), N, 's')
            assert sign_at(za, ua, targets[n]) < 0 < sign_at(zb, ub, targets[n])
            found.append(a)
            if len(found) == 3:
                return True
            if sign_at(z, u, targets[len(found)]) > 0:
                raise RuntimeError('two turns in one step')
        state['prev'] = (s, z, u)
        return False

    # state at s = 8 is needed as the first 'prev'; integrate to 8 then continue
    z8, u8 = C.integrate(Fraction(0), 8, N)
    state['prev'] = (Fraction(8), z8, u8)
    assert sign_at(z8, u8, targets[0]) < 0
    # continue in steps of 1/4 from s = 8
    s, z, u = Fraction(8), z8, u8
    h = I.of(Fraction(1, 4))
    while len(found) < 3:
        z, u = step(z, u, h, N, 's')
        s += Fraction(1, 4)
        if record(s, z, u):
            break

    published = {1: Fraction('7.138e14'), 2: Fraction('6.746e65'), 3: Fraction('1.946e151')}
    stated = {1: ('7.138398', '7.138399', 14), 2: ('6.747262', '6.747264', 65), 3: ('1.948653', '1.948655', 151)}
    allok = True
    print('turns.py: v = 0, 2 theta(s_n) = 4 pi n, sign certified at both ends of [a, a + 2^-28]')
    print(f'pi in [{float(PI.lo_f())!r}, {float(PI.hi_f())!r}], width {float(PI.width()):.1e}')
    print()
    for n, a in zip((1, 2, 3), found):
        b = a + Fraction(1, 2 ** GRID)
        ta = exp_interval(I.of(a))
        tb = exp_interval(I.of(b))
        lo, hi = ta.lo_f(), tb.hi_f()
        txt, L, H = outward(lo, hi, 6)
        slo, shi, e = stated[n]
        holds = Fraction(slo) * 10 ** e < lo and hi < Fraction(shi) * 10 ** e
        allok &= holds
        mid = (lo + hi) / 2
        rel = published[n] / mid - 1
        print(f'n = {n}: s_n in ({float(a):.12f}, {float(b):.12f})  [a = {a.numerator}/2^{GRID}]')
        print(f'       t_n in {txt};  inside the note\'s ({slo}, {shi}) x 10^{e}: {holds}')
        print(f'       Berry-Shukla Table 3 prints {float(published[n]):.3e}; relative difference {float(rel):+.2e}')
    print()
    print('All stated enclosures verified.' if allok else 'SOME CHECK FAILED.')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
