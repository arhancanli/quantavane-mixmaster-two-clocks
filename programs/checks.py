#!/usr/bin/env python3
"""Illustrations for the paper "The quantum mixmaster universe with two clocks: what holds for every boundary condition".

Floating-point tests of four formulas that the proofs use, with controls: false statements that the same test has to reject.
They are illustrations and not a part of the proofs.
  1. the potential of the types VIII and IX along the inward field (Lemma on the inward field)
  2. the two commutator identities, with coth (scalar clock) and with tanh (fluid clock), for potentials that change their sign
  3. the wave packets in a channel, for dust, radiation and other fluids
  4. the closed isotropic universe with positive cosmological constant and the scalar clock: the longest mean time at large
     volume, over ALL walls at infinite volume
Needs Python 3.9 or newer and numpy.

On one threshold: in part 2 a false version of an identity counts as rejected if it misses by more than 1e-3. In the first run
some true statements failed as well, because of errors in the numerics (5e-3 and 6e-2 for the two identities), and these were
repaired. The second run still asked for 1e-2, which two false versions did not reach, and then the threshold was lowered. The true
identities hold to 1e-8 and 4e-12, the false versions miss by at least 3.3e-3 and 3.7e-3. So 1e-3 lies a factor of about 1e5
above the error of the identities and a factor of more than 3 below the error of the false versions.
"""
import sys
from math import factorial
import numpy as np

BAD = []


def check(name, ok, text=''):
    print(('ok    ' if ok else 'FAILED') + ' ' + name + (': ' + text if text else ''), flush=True)
    if not ok:
        BAD.append(name)


# ---------------------------------------------------------------------------------------------------------------- 1
N3 = np.array([[.5, 3 ** .5 / 2], [.5, -3 ** .5 / 2], [-1., 0.]])
SIGNS = {'IX': (1, 1, 1), 'VIII': (1, 1, -1)}


def pot(a, b, sg):
    e = np.exp(2 * (a + 2 * b @ N3.T))
    P = 3 * (e ** 2).sum(1)
    for i in range(3):
        for j in range(i):
            P = P - 6 * sg[i] * sg[j] * e[:, i] * e[:, j]
    return P, e


def field_derivative(a, b, c, sg):
    """(d_a + c.grad) P by formula (2.2) of the paper."""
    P, e = pot(a, b, sg)
    xi = 1 + 2 * c @ N3.T
    Z = 12 * (xi * e ** 2).sum(1)
    for i in range(3):
        for j in range(i):
            Z = Z - 12 * sg[i] * sg[j] * (xi[:, i] + xi[:, j]) * e[:, i] * e[:, j]
    return Z, P


def points(rng, a, n):
    """random shapes near the walls, in the corners and channels, and inside; only points with x_i < 6"""
    k = rng.integers(0, 3, n)
    ni = N3[k]
    ti = np.stack([-ni[:, 1], ni[:, 0]], 1)
    t, u = rng.uniform(-8, 6, n), rng.uniform(-1.2, 1.2, n) * abs(a)
    walls = ((t - a) / 2)[:, None] * ni + u[:, None] * ti
    r, w = abs(a) + rng.uniform(-10, 200, n), rng.normal(0, 1, n) * 10 ** rng.uniform(-8, .5, n)
    channels = -r[:, None] * ni + w[:, None] * ti
    b = np.concatenate([walls, channels, rng.uniform(-1, 1, (n, 2)) * abs(a)])
    return b[(a + 2 * b @ N3.T).max(1) < 6]


def excess(rng, a, d, kap, sg, speed, growth=13., n=100000):
    """largest value of ZP - growth*d*(P+9e^{4a}) - kap, less the rounding errors of the differences e_i - e_j"""
    b = points(rng, a, n)
    c = -speed * b / np.sqrt(d ** -4 + (b ** 2).sum(1))[:, None]
    Z, P = field_derivative(a, b, c, sg)
    noise = 1e-13 * np.exp(4 * (a + 2 * b @ N3.T)).sum(1)
    return (Z - growth * d * (P + 9 * np.exp(4 * a)) - kap - noise).max()


def part1():
    rng = np.random.default_rng(7)
    b, c, h = rng.uniform(-1, 1, (2000, 2)), rng.uniform(-1, 1, (2000, 2)), 1e-5
    for name, sg in SIGNS.items():
        Z, _ = field_derivative(-.3, b, c, sg)
        D = (pot(-.3 + h, b + h * c, sg)[0] - pot(-.3 - h, b - h * c, sg)[0]) / (2 * h)
        check('derivative of the potential along a field, type ' + name, np.abs(D - Z).max() < 1e-5 * np.abs(Z).max())
    w = pot(0., rng.uniform(-2, 2, (400000, 2)), SIGNS['IX'])[0].min()
    check('W >= -9 for type IX', -9 - 1e-9 <= w < -8.99, 'smallest sampled value %.5f' % w)
    check('W >= 0 for type VIII', pot(0., rng.uniform(-2, 2, (400000, 2)), SIGNS['VIII'])[0].min() >= 0)
    for name, sg in SIGNS.items():
        for d in (.125, .1, .05):
            kap = .01
            L = np.log(1 / min(d / 144, kap ** .5 / 18))
            a0 = max(L / d, 2 * 2 ** .5 * d ** -2.5)
            good = max(excess(rng, -a0, d, kap, sg, 1 - d), excess(rng, -10 * a0, d, kap, sg, 1 - d))
            check('inward field, type %s, d = %.3f, a = -%.0f and ten times that' % (name, d, a0), good <= 0)
            ctrl = [excess(rng, -a0, d, kap, sg, v) for v in (0., d - 1, .5 * (1 - d))] + [excess(rng, -a0, d, kap, sg, 1 - d, 0.)]
            check('  controls: no field, outward field, half the speed, no growth at all', min(ctrl) > 1,
                  'violated by ' + ', '.join('%.0e' % x for x in ctrl))


# ---------------------------------------------------------------------------------------------------------------- 2
def part2():
    n, L = 24576, 240.
    a = (np.arange(n) - n // 2) * L / n
    da = L / n
    p = 2 * np.pi * np.fft.fftfreq(n, da)
    s = slice(n // 2 - 1000, n // 2 + 1000)                     # |a| < 9.8
    v = a[s][:, None] - a[s][None, :]
    mult = lambda f, u: np.fft.ifft(f * np.fft.fft(u))
    ip = lambda f, g: (np.conj(f) * g).sum() * da

    def quotient(al, be):
        with np.errstate(all='ignore'):
            return np.where(abs(v) < 1e-9, al / be, np.sinh(al * v) / np.sinh(be * v))

    # sigma: a bump on (-P0, P0) with integral 1; F = p.v. integral of sigma(p') coth(pi (p-p')/K)
    P0, K = 1.5, 6.
    x, wx = np.polynomial.legendre.leggauss(200)
    raw = lambda q: np.where(abs(q) < P0, np.exp(-1 / np.maximum(1 - (q / P0) ** 2, 1e-12)), 0)
    norm = (raw(P0 * x) * wx).sum() * P0
    sig = lambda q: raw(q) / norm
    q_in = abs(p) < 40
    F = np.sign(p) * 1.
    y = np.linspace(0, 1, 4001)
    for i in np.nonzero(q_in)[0]:
        lo, hi = max(0., abs(p[i]) - P0), abs(p[i]) + P0        # there sigma(p-r) or sigma(p+r) is not 0; midpoint rule in r
        rr = lo + (hi - lo) * (y[1:] + y[:-1]) / 2
        F[i] = np.sign(p[i]) * ((sig(abs(p[i]) - rr) - sig(abs(p[i]) + rr)) / np.tanh(np.pi * rr / K)).sum() * (hi - lo) / 4000
    vv = np.arange(-2000, 2001) * da                            # s(v) = Fourier transform of sigma on the grid of differences
    s1 = (sig(P0 * x)[None, :] * wx * P0 * np.cos(vv[:, None] * P0 * x)).sum(1)
    idx = np.rint(v / da).astype(int) + 2000
    s_v = s1[idx]
    worst, wctrl = 0., 1e9
    for lam, w4, p0 in ((1., -9., 0.), (.3, -9., 1.2), (1., -9., -2.), (0.5, 2., 1.)):
        u = np.exp(-1.5 * a ** 2 + 1j * p0 * a)
        U = np.where(a < 9, 12 * lam * np.exp(6 * np.minimum(a, 9)) + w4 * np.exp(4 * np.minimum(a, 9)), 0)
        Fu = mult(F, u)
        lhs = (1j * (ip(Fu, U * u) - ip(U * u, Fu))).real
        z = (np.exp(2 * a) * u)[s]
        R = K / np.pi * w4 * (np.conj(z) @ ((quotient((K - 4) / 2, K / 2) * s_v) @ z)).real * da * da
        main = 2 * K * ip(mult(sig(p), u), U * u).real
        scale = abs(main) + abs(R)
        worst, wctrl = max(worst, abs(lhs - main + R) / scale), min(wctrl, abs(lhs - main) / scale)
    check('commutator identity with coth, potentials 12 Lambda e^{6a} + W e^{4a}', worst < 1e-5, 'relative error %.1e' % worst)
    check('  control: the same without the term of the curvature', wctrl > 1e-3, 'relative error at least %.1e' % wctrl)
    worst, wctrl, low = 0., 1e9, 1e9
    for k, Kp in ((4., 4.), (4., 6.5), (6., 6.5), (2., 7.)):
        for p0 in (0., 1.3, -2.):
            u = np.exp(-a ** 2 / 2 + 1j * p0 * a)
            U = np.where(a < 12, np.exp(k * np.minimum(a, 12)), 0)
            z = (np.exp(k * a / 2) * u)[s]
            rhs = Kp / np.pi * (np.conj(z) @ (quotient(k / 2, Kp / 2) @ z)).real * da * da
            out = []
            for g in (Kp, Kp + 2):
                Tu = mult(np.tanh(np.pi * p / g), u)
                out.append((1j * (ip(Tu, U * u) - ip(U * u, Tu))).real)
            worst, wctrl, low = max(worst, abs(out[0] / rhs - 1)), min(wctrl, abs(out[1] / rhs - 1)), min(low, rhs)
    check('commutator identity with tanh, twelve cases', worst < 1e-6 and low > 0, 'relative error %.1e, all values positive' % worst)
    check('  control: tanh with another width', wctrl > 1e-3, 'relative error at least %.1e' % wctrl)


# ---------------------------------------------------------------------------------------------------------------- 3
D = 16                                                          # Taylor polynomials in (b, x), total degree < D


def mul(f, g):
    h = np.zeros((D, D))
    for i in range(D):
        for j in range(D - i):
            if f[i, j] != 0:
                h[i:, j:] += f[i, j] * g[:D - i, :D - j]
    return np.where(np.add.outer(np.arange(D), np.arange(D)) < D, h, 0)


def expo(c, k, m):
    f = np.zeros((D, D))
    for i in range(D):
        for j in range(D - i):
            f[i, j] = c * k ** i / factorial(i) * m ** j / factorial(j)
    return f


def root(f):
    g = np.zeros((D, D))
    g[0, 0] = f[0, 0] ** .5
    for _ in range(D + 2):
        g = g + (f - mul(g, g)) / (2 * g[0, 0])
    return g


def db(f):
    h = np.zeros((D, D)); h[:-1] = f[1:] * np.arange(1, D)[:, None]; return h


def dx(f):
    h = np.zeros((D, D)); h[:, :-1] = f[:, 1:] * np.arange(1, D)[None, :]; return h


def residual(s, E, t, sg, kp, drop='', K=8., b0=.12):
    """|(H-E)psi_t|_s/|psi_t|_s for the packet of Section 3. The potential is computed from its first formula in (a, beta)."""
    m = 3 - kp
    N = K * np.exp(max(3 + kp, s) * t / 2)
    V = 3 * np.exp(4 * kp * t) / N ** 2 * expo(1, 4, -8) + expo(E * np.exp(s * t) / N ** 2, s, 0)
    if drop != 'zero-point energy':
        V += np.exp(m * t) / N ** 2 * expo(12, 2, 2)
    if drop != 'third radius':
        V -= sg * np.exp((3 + kp) * t) / N ** 2 * expo(12, 4, -2)
    X = np.zeros((D, D)); X[0, 1] = 1
    S = X.copy()
    for _ in range(D + 2):
        Sx = dx(S)
        r = root(mul(Sx, Sx) + V)
        S = X.copy(); S[1:] += r[:-1] / np.arange(1, D)[:, None]
    ev = lambda f: np.polynomial.polynomial.polyval2d(b, x, f)
    b1 = np.linspace(-b0, b0, 33)[1:-1]
    b, x, z = np.meshgrid(b1, b1, np.linspace(-2.6, 2.6, 101), indexing='ij')
    bump = lambda r: np.exp(-1 / np.maximum(1 - r * r, 1e-300)) * (abs(r) < 1)

    def A(b, x):
        w = 12 * np.exp(2 * b + 2 * x)
        return bump(b / b0) * bump(x / b0) * (w / np.pi) ** .25 * np.exp(-w * z * z / 2)
    h = 1.5e-3
    c1 = [(1, 8 / 12), (-1, -8 / 12), (2, -1 / 12), (-2, 1 / 12)]
    c2 = [(0, -30 / 12), (1, 16 / 12), (-1, 16 / 12), (2, -1 / 12), (-2, -1 / 12)]
    A0, w = A(b, x), 12 * np.exp(2 * b + 2 * x)
    Ab, Ax = sum(c * A(b + k * h, x) for k, c in c1) / h, sum(c * A(b, x + k * h) for k, c in c1) / h
    Abb, Axx = sum(c * A(b + k * h, x) for k, c in c2) / h ** 2, sum(c * A(b, x + k * h) for k, c in c2) / h ** 2
    a, bp, bm = b + t, (1 - kp) * t / 2 + x, np.exp(-m * t / 2) * z
    e1, e2, e3 = np.exp(2 * (a + bp + 3 ** .5 * bm)), np.exp(2 * (a + bp - 3 ** .5 * bm)), np.exp(2 * (a - 2 * bp))
    P = 3 * (e1 - e2) ** 2 + 3 * e3 ** 2 - 6 * sg * e3 * (e1 + e2)
    sb, sx = ev(db(S)), ev(dx(S))
    res = N ** 2 * (sb ** 2 - sx ** 2) * A0 - 1j * N * (2 * sb * Ab - 2 * sx * Ax + (ev(db(db(S))) - ev(dx(dx(S)))) * A0) - (Abb - Axx)
    res += -np.exp(m * t) * (w - w * w * z * z) * A0 - (P + E * np.exp(s * a)) * A0
    return ((np.exp(-s * a) * abs(res) ** 2).sum() / (np.exp(s * a) * A0 ** 2).sum()) ** .5


def part3():
    for name, sg in (('IX', 1), ('VIII', -1)):
        for text, s, E, kp in (('dust', 3., 1., .3), ('dust', 3., -50., .3), ('radiation', 2., 3., .3), ('w = 5/12', 1.75, 2., .3), ('w = 1/2', 1.5, 2., 0.)):
            r6, r8 = residual(s, E, 6., sg, kp), residual(s, E, 8., sg, kp)
            slope, pred = np.log(r8 / r6) / 2, max(3 + kp, s) / 2 - s
            check('channel packet, type %s, %s, E = %g' % (name, text, E), abs(slope - pred) < .01,
                  'error %.2e at t = 8, exponent %.3f, predicted %.3f' % (r8, slope, pred))
        for drop in ('zero-point energy', 'third radius'):
            slope = np.log(residual(3., 1., 7., sg, 0., drop) / residual(3., 1., 5., sg, 0., drop)) / 2
            check('  control, type %s: without the %s the error does not fall' % (name, drop), slope > -.1, 'exponent %.3f' % slope)


# ---------------------------------------------------------------------------------------------------------------- 4
def longest_time(Lam, lam, method, n, a1=0., top=2.4, left=-7., curv=9.):
    """4 * largest eigenvalue of A^{-1} M: the largest mean time at a >= a1, over all walls, of narrow packets with p_phi^2 near lam.
    u'' = -Q u, Q = lam - 9 e^{4a} + 12 Lam e^{6a} (curv = 9); M = integral of u_i u_j over a >= a1, A = amplitude at a = -infinity."""
    Q = lambda a: lam - curv * np.exp(4 * a) + 12 * Lam * np.exp(6 * a)
    M = np.zeros((2, 2))
    n1 = int(n * .8)
    grid = np.concatenate([np.log(np.linspace(np.exp(3 * top), np.exp(3 * a1), n1 + 1)) / 3, np.linspace(a1, left, n - n1 + 1)[1:]])
    q0 = Q(top) ** .25
    Y = np.diag([1 / q0, q0])                                   # rows u, u'; columns two solutions
    for a, b in zip(grid[:-1], grid[1:]):
        h = b - a
        if method == 'constant':                                # exact solution for the value of Q in the middle
            q = Q((a + b) / 2)
            k = complex(q) ** .5
            c, sn = np.cos(k * h).real, (np.sin(k * h) / k).real
            Y1 = np.array([[c, sn], [-q * sn, c]]) @ Y
        else:                                                   # Runge and Kutta
            q1, q2, q3 = Q(a), Q((a + b) / 2), Q(b)
            f = lambda q, Y: np.array([Y[1], -q * Y[0]])
            k1 = f(q1, Y); k2 = f(q2, Y + h / 2 * k1); k3 = f(q2, Y + h / 2 * k2); k4 = f(q3, Y + h * k3)
            Y1 = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if b >= a1 - 1e-12:
            um = (Y[0] + Y1[0]) / 2 + h / 8 * (Y[1] - Y1[1])
            M += -h / 6 * (np.outer(Y[0], Y[0]) + 4 * np.outer(um, um) + np.outer(Y1[0], Y1[0]))
        Y = Y1
    A = np.outer(Y[0], Y[0]) + np.outer(Y[1], Y[1]) / lam
    # largest eigenvalue of A^{-1} M for symmetric 2x2 matrices
    det = lambda B: B[0, 0] * B[1, 1] - B[0, 1] ** 2
    dA = 1. / lam                                               # det A = (Wronskian)^2/lam, without cancellation
    tr = (A[1, 1] * M[0, 0] + A[0, 0] * M[1, 1] - 2 * A[0, 1] * M[0, 1]) / dA
    return 4 * (tr / 2 + (max(tr * tr / 4 - det(M) / dA, 0)) ** .5)


def part4():
    free = longest_time(1e-9, 400., 'constant', 4000, a1=0., top=1., left=-7., curv=0.)
    exact = 2 + 2 * abs(np.sin(20.)) / 20
    check('test of the method: free motion with p_phi = 20 to a wall at the distance 1', abs(free / exact - 1) < 1e-4, '%.5f, exact %.5f' % (free, exact))
    times = []
    for Lam in (1., .5, .25, .125):
        t1 = longest_time(Lam, .25, 'constant', 40000)
        t2 = longest_time(Lam, .25, 'Runge', 40000)
        times.append(t1)
        check('Lambda = %.3f, p_phi^2 = 0.25: longest mean time at a >= 0 over all walls is finite' % Lam, abs(t2 / t1 - 1) < 1e-3,
              '%.4g and %.4g by two methods' % (t1, t2))
    rate = [np.log(times[i + 1] / times[i]) / (1 / L2 - 1 / L1) for i, (L1, L2) in enumerate(((1., .5), (.5, .25), (.25, .125)))]
    check('  it grows exponentially in 1/Lambda', all(1. < x < 2. for x in rate), 'exponents ' + ', '.join('%.2f' % x for x in rate))
    check('  control: a bound that does not depend on Lambda is false', times[-1] > 100 * times[0], 'factor %.1e' % (times[-1] / times[0]))


if __name__ == '__main__':
    part1(); part2(); part3(); part4()
    print('RESULT ' + ('ALL CHECKS PASSED' if not BAD else '%d CHECKS DID NOT PASS' % len(BAD)))
    sys.exit(1 if BAD else 0)
