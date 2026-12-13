"""certify.py -- interval enclosures for "The Berry-Shukla connection constant at rest and its two zeros".

Standard library only.  Run:  python3 -I certify.py            (all results in the note)
                              python3 -I certify.py v [N S d]   (one velocity)

Arithmetic.  Every number is an interval [lo, hi] whose endpoints are integer multiples of 2^-160,
stored as Python integers.  Sums are exact; after a multiplication, division or reciprocal the lower
endpoint is rounded down and the upper endpoint up.

One Taylor step of length h for a state (x, V), either (r, r') in t or (z, u) in s = log t:
  1. A priori box.  U = [V] widened by 1 on each side; Xb = [x] widened by h max|U|; time box
     [t0, t0+h].  Check Xb > 0 and h sup|V'| < 1 on the box, so the solution stays in (Xb, U).
  2. Remainder.  The order-N Taylor coefficients, evaluated by the recurrences on the whole box,
     enclose the Lagrange remainder terms X_N(xi) h^N and V_N(xi) h^N.
  3. Mean-value form for orders 0..N-1.  With c the midpoint of the starting box,
        T([x]) is contained in T(c) + DT([x]) ([x] - c),
     where T is the degree N-1 Taylor polynomial at the step length h, viewed as a function of the
     starting state, and DT is its Jacobian, obtained by running the same recurrences on
     (value, d/dx, d/dV) triples over the starting box.
Evaluating T directly on the starting intervals instead (the dependency effect) makes the enclosure
grow by about a factor e per unit of s; at v = 0 the a priori check then fails at s = 43.
"""
import sys
from fractions import Fraction

P = 160
ONE = 1 << P


def _cdiv(a, b):
    return -((-a) // b)


class I:
    """Closed interval with endpoints in 2^-160 Z."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi

    @staticmethod
    def of(x):
        if isinstance(x, I):
            return x
        if isinstance(x, int):
            return I(x << P)
        f = Fraction(x)
        return I((f.numerator << P) // f.denominator, _cdiv(f.numerator << P, f.denominator))

    def __add__(s, o):
        o = I.of(o)
        return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __sub__(s, o):
        o = I.of(o)
        return I(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return I.of(o) - s

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __mul__(s, o):
        if isinstance(o, int):
            return I(s.lo * o, s.hi * o) if o >= 0 else I(s.hi * o, s.lo * o)
        o = I.of(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(min(p) >> P, -((-max(p)) >> P))
    __rmul__ = __mul__

    def __truediv__(s, o):
        if isinstance(o, int):
            if o > 0:
                return I(s.lo // o, _cdiv(s.hi, o))
            return I(s.hi // o, _cdiv(s.lo, o))
        o = I.of(o)
        if not (o.lo > 0 or o.hi < 0):
            raise ZeroDivisionError('divisor interval contains zero')
        q = [(a << P, b) for a in (s.lo, s.hi) for b in (o.lo, o.hi)]
        return I(min(a // b for a, b in q), max(_cdiv(a, b) for a, b in q))

    def __rtruediv__(s, o):
        return I.of(o) / s

    def mid(s):
        return I((s.lo + s.hi) >> 1)

    def mag(s):
        return I(max(abs(s.lo), abs(s.hi)))

    def hull(s, o):
        return I(min(s.lo, o.lo), max(s.hi, o.hi))

    def width(s):
        return Fraction(s.hi - s.lo, ONE)

    def lo_f(s):
        return Fraction(s.lo, ONE)

    def hi_f(s):
        return Fraction(s.hi, ONE)


class D:
    """Value interval with its two partial derivatives (d/dx, d/dV) at the start of a step."""
    __slots__ = ('v', 'a', 'b')

    def __init__(s, v, a, b):
        s.v, s.a, s.b = v, a, b

    def __add__(s, o):
        if isinstance(o, D):
            return D(s.v + o.v, s.a + o.a, s.b + o.b)
        return D(s.v + o, s.a, s.b)
    __radd__ = __add__

    def __sub__(s, o):
        if isinstance(o, D):
            return D(s.v - o.v, s.a - o.a, s.b - o.b)
        return D(s.v - o, s.a, s.b)

    def __mul__(s, o):
        if isinstance(o, D):
            return D(s.v * o.v, s.a * o.v + s.v * o.a, s.b * o.v + s.v * o.b)
        return D(s.v * o, s.a * o, s.b * o)
    __rmul__ = __mul__

    def __truediv__(s, o):
        if isinstance(o, D):
            q = s.v / o.v
            return D(q, (s.a - q * o.a) / o.v, (s.b - q * o.b) / o.v)
        return D(s.v / o, s.a / o, s.b / o)


def cube_inv(x):
    if isinstance(x, D):
        c = 1 / (x.v * x.v * x.v)
        f = (c * -3) / x.v
        return D(c, f * x.a, f * x.b)
    return 1 / (x * x * x)


def coeffs(x0, V0, N, mode, t0=None):
    """Taylor coefficients X_0..X_N, V_0..V_N at the current point.
    b_k are the coefficients of x^-3 (from x b' = -3 x' b);
    (k+1) V_{k+1} = t0^2 b_k + 2 t0 b_{k-1} + b_{k-2} in t,  = b_k - V_k in s."""
    X = [x0]
    V = [V0]
    b = [cube_inv(x0)]
    for k in range(N):
        if k >= 1:
            acc = X[1] * b[k - 1] * (k + 2)
            for i in range(2, k + 1):
                acc = acc + X[i] * b[k - i] * (k + 2 * i)
            b.append(acc / (X[0] * (-k)))
        X.append(V[k] / (k + 1))
        if mode == 't':
            rhs = b[k] * (t0 * t0)
            if k >= 1:
                rhs = rhs + b[k - 1] * (t0 * 2)
            if k >= 2:
                rhs = rhs + b[k - 2]
        else:
            rhs = b[k] - V[k]
        V.append(rhs / (k + 1))
    return X, V


def horner(C, h):
    r = C[-1]
    for c in reversed(C[:-1]):
        r = r * h + c
    return r


class APrioriFailure(Exception):
    pass


def step(x, V, h, N, mode, t0=None):
    U = I(V.lo - ONE, V.hi + ONE)
    reach = h * U.mag()
    Xb = I(x.lo - reach.hi, x.hi + reach.hi)
    if Xb.lo <= 0:
        raise APrioriFailure('position box reaches zero')
    if mode == 't':
        tb = t0.hull(t0 + h)
        Vp = (tb * tb) / (Xb * Xb * Xb)
    else:
        tb = None
        Vp = 1 / (Xb * Xb * Xb) - U
    if (h * Vp.mag()).hi >= ONE:
        raise APrioriFailure('h sup|V\'| >= 1')
    Xr, Vr = coeffs(Xb, U, N, mode, tb)              # order-N coefficients on the box
    cx, cV = x.mid(), V.mid()
    Xc, Vc = coeffs(cx, cV, N - 1, mode, t0)          # T(c)
    zero, one = I(0), I(ONE)
    Xd, Vd = coeffs(D(x, one, zero), D(V, zero, one), N - 1, mode, t0)   # DT over [x]
    xc, vc = horner(Xc, h), horner(Vc, h)
    xd, vd = horner(Xd, h), horner(Vd, h)
    dx, dV = x - cx, V - cV
    hN = h
    for _ in range(N - 1):
        hN = hN * h
    xn = xc + xd.a * dx + xd.b * dV + Xr[N] * hN
    Vn = vc + vd.a * dx + vd.b * dV + Vr[N] * hN
    return xn, Vn


SCHEDULE = [(0, 3, 24), (3, 8, 8)]   # (from, to, 1/h) in s; then steps 1/4 from 8 to S


def integrate(v, S, N=24, record=None):
    """Enclose (z, u) at s = S.  Optionally call record(s, z, u) after every step in s >= 8."""
    r, rp = I(ONE), I.of(v)
    h = I.of(Fraction(1, 16))
    for k in range(16):
        r, rp = step(r, rp, h, N, 't', I.of(Fraction(k, 16)))
    z, u = r, rp - r
    for a, b, den in SCHEDULE + [(8, S, 4)]:
        hh = I.of(Fraction(1, den))
        for k in range((b - a) * den):
            z, u = step(z, u, hh, N, 's')
            if record is not None and a == 8:
                if record(Fraction(a) + Fraction(k + 1, den), z, u):
                    return z, u
    return z, u


def log_interval(z):
    """log z = 2 arctanh(y), y = (z-1)/(z+1), 160 terms; tail in [0, y^321] for 0 <= y <= 3/4."""
    y = (z - 1) / (z + 1)
    if y.lo < 0 or y.hi > (3 * ONE) // 4:
        raise ValueError('log: y outside [0, 3/4]')
    y2 = y * y
    term = y
    s = I(0)
    for k in range(160):
        s = s + term / (2 * k + 1)
        term = term * y2
    s = s * 2
    tail = y                 # y^321
    for _ in range(320):
        tail = tail * y
    return I(s.lo, s.hi + tail.hi)


def tail_coeffs(d):
    a = [1]
    for j in range(1, d + 1):
        a.append((2 * j + 1) * sum(a[i] * a[j - 1 - i] for i in range(j)))
    return a


def kb_bounds(v, N=24, S=48, d=10):
    """Return (lower, upper, details) for K_B(v) using (3) and (5)."""
    z, u = integrate(v, S, N)
    X = z * z * z * z
    w = z * z * z * u
    q = 1 / X
    B = S - X / 4 + log_interval(z) * 3 + 1 - w
    a = tail_coeffs(d)
    qp = [I(ONE)]
    for j in range(1, d + 1):
        qp.append(qp[-1] * q)
    Pq = sum((qp[j] * a[j] for j in range(d + 1)), I(0))
    Qq = Pq + qp[d] * a[d]
    dQ = sum((qp[j - 1] * (j * a[j]) for j in range(1, d + 1)), I(0)) + qp[d - 1] * (d * a[d])
    RQ = Qq - 1 - q * Qq * Qq * 3 - q * q * Qq * dQ * 4      # R[Q](q*), same interval arithmetic
    ok = Pq.hi < w.lo and w.hi < Qq.lo and RQ.lo > 0
    TP = sum((qp[j] * a[j] / j for j in range(1, d + 1)), I(0)) * 3 / 4
    TQ = TP + qp[d] * a[d] * 3 / (4 * d)
    lo = (B - TQ).lo_f()
    hi = (B - TP).hi_f()
    return lo, hi, dict(ok=ok, w=w, B=B, z=z, u=u)


def fmt(f, digits):
    """Decimal string of a Fraction, `digits` significant digits, plain truncation (for display only;
    the claims below are checked exactly against the decimal bounds in the note)."""
    from decimal import Decimal, getcontext
    getcontext().prec = digits
    return str(Decimal(f.numerator) / Decimal(f.denominator))


# Bounds stated in the note: (v, lower, upper)
TABLE = [
    ('0',            '-0.00664305551', '-0.00664305549'),
    ('0.0017744138', '-3.31e-10',      '-3.19e-10'),
    ('0.0017744140', '4.18e-10',       '4.30e-10'),
    ('1',            '2.34259',        '2.34260'),
    ('1.9849609734', '3.83e-10',       '3.96e-10'),
    ('1.9849609735', '-3.00e-10',      '-2.87e-10'),
    ('2',            '-0.10414',       '-0.10413'),
]


def main():
    import time
    if len(sys.argv) > 1:
        v = Fraction(sys.argv[1])
        N, S, d = ([int(x) for x in sys.argv[2:]] + [24, 48, 10][len(sys.argv) - 2:])[:3]
        lo, hi, det = kb_bounds(v, N, S, d)
        print(f'v = {sys.argv[1]}, (N,S,d) = ({N},{S},{d}): {fmt(lo, 16)} < K_B(v) < {fmt(hi, 16)};'
              f' comparison hypotheses hold: {det["ok"]}')
        return
    allok = True
    print('certify.py: endpoints in 2^-160 Z, outward rounding, mean-value Taylor steps')
    print('Main calculation: N = 24, (S, d) = (48, 10); steps 1/16 in t on [0,1], then 1/24, 1/8, 1/4 in s')
    print()
    print(f'{"v":>14}  {"lower bound for K_B(v)":>24}  {"upper bound for K_B(v)":>24}  tail hyp.  note bound holds')
    for vs, nlo, nhi in TABLE:
        t0 = time.time()
        lo, hi, det = kb_bounds(Fraction(vs))
        holds = det['ok'] and Fraction(nlo) <= lo and hi <= Fraction(nhi)
        allok &= holds
        print(f'{vs:>14}  {fmt(lo, 16):>24}  {fmt(hi, 16):>24}  {str(det["ok"]):>9}  {holds}  ({time.time()-t0:.1f} s)')
    print()
    # Short sign certificate at s = 100
    z, u = integrate(Fraction(0), 100)
    X = z * z * z * z
    w = z * z * z * u
    B = 100 - X / 4 + log_interval(z) * 3 + 1 - w
    c1 = Fraction('1.00735') < w.lo_f() and w.hi_f() < Fraction('1.00736')
    c2 = Fraction('-0.001196') < B.lo_f() and B.hi_f() < Fraction('-0.001195')
    allok &= c1 and c2
    print('Short certificate, v = 0, s = 100:')
    print(f'  w in [{fmt(w.lo_f(), 17)}, {fmt(w.hi_f(), 17)}]   1.00735 < w < 1.00736: {c1}')
    print(f'  B in [{fmt(B.lo_f(), 17)}, {fmt(B.hi_f(), 17)}]   -0.001196 < B < -0.001195: {c2}')
    print('  Since w > 1, B is a strict upper bound for K_B(0), so K_B(0) < -0.001195 < 0.')
    print()
    lo, hi, det = kb_bounds(Fraction(0), 28, 64, 12)
    c3 = det['ok'] and Fraction('-0.006643055500989') < lo and hi < Fraction('-0.006643055500965')
    allok &= c3
    print('Repeat at (N, S, d) = (28, 64, 12), v = 0:')
    print(f'  {fmt(lo, 16)} < K_B(0) < {fmt(hi, 16)};  tail hypotheses: {det["ok"]};'
          f'  inside (-0.006643055500989, -0.006643055500965): {c3}')
    print()
    print('All stated bounds verified.' if allok else 'SOME CHECK FAILED.')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
