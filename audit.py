"""Cross-check the cut test, extremal formulas and an on-shell amplitude."""

from itertools import product
from math import comb
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp
import sympy as s
from verify import read, cuts


def need(ok):
    if not ok:
        raise ArithmeticError("failed audit")


def sample():
    r = s.sqrt
    v = s.Matrix([r(3), r(3), r(2), 1]) / 3
    a = s.Matrix(
        [
            [Q(1, 4), Q(1, 4), r(6) / 12, r(3) / 3],
            [Q(1, 4), Q(1, 4), r(6) / 4, 0],
            [r(6) / 12, r(6) / 4, 0, 0],
            [r(3) / 3, 0, 0, 0],
        ]
    )
    need(
        a == a.T
        and all(a[i, j] == 0 for i, j in product(range(4), repeat=2) if i + j > 3)
    )
    need(a * v == v and v.dot(v) == 1 and a.rank() == 4)
    t = s.Symbol("z")
    need(
        s.expand(a.charpoly(t).as_expr() - (t - 1) * (t - Q(1, 2)) * (t + Q(1, 2)) ** 2)
        == 0
    )
    print("section 8: characteristic polynomial", s.factor(a.charpoly(t).as_expr()))
    case = read(Path(__file__).with_name("example.json"))
    need(case["feasible"] and case["rank_at_least"] == 4)
    need(not read(Path(__file__).with_name("excluded.json"))["feasible"])
    for bad in [[], [0, 0], [-1, 2], [1.0, 2], [True, 1], {"x": 1}]:
        try:
            cuts(bad)
        except ValueError:
            continue
        raise ArithmeticError("bad input accepted")
    return a, v


def thresholds():
    # Instead of orthogonal polynomials, use monomials and exact moment matrices.
    for gaussian in (False, True):
        mom = [s.Integer(1)]
        for j in range(1, 34):
            mom.append(
                mom[-1] * s.Rational(2 * j - 1, 4)
                if gaussian
                else s.Rational(1, 2 * j + 1)
            )
        base = 4 if gaussian else 1
        for n in range(1, 17):
            g = s.Matrix(n, n, lambda i, j: mom[i + j + 1])
            b = s.Matrix(mom[:n])
            inv = g.inv()
            need(g.det() > 0)
            optimum = base + b.dot(inv * b)
            need(optimum / base == Q(4**n, comb(2 * n, n)) ** (1 if gaussian else 2))
            # Evaluate an alternating rational linear combination of normalized
            # optimal polynomials directly, compare to the diagonal loss.
            polys = [s.zeros(n, 1)]
            for j in range(1, n + 1):
                coeff = -g[:j, :j].inv() * b[:j, :]
                polys.append(coeff.col_join(s.zeros(n - j, 1)))
            alphas = [s.Rational((-1) ** j * (j + 1), n + 3) for j in range(n)]
            alphas.append(1 - sum(alphas))
            x = sum((al * poly for al, poly in zip(alphas, polys)), s.zeros(n, 1))
            vals = [base - b.dot(poly) for poly in polys]
            actual = base - 2 * b.dot(x) - x.dot(g * x)
            need(
                optimum - actual
                == sum(
                    (vals[j + 1] - vals[j]) * sum(alphas[: j + 1]) ** 2
                    for j in range(n)
                )
            )
        print(
            "monomial checks:",
            "Gaussian" if gaussian else "sharp",
            "orders 1 to 16, exact",
        )


def exhaustive():
    # Compare every cut with a direct integer check and the rank obstruction
    # with exhaustive choices of row-span increases in the upper half.
    ct = 0
    for n in range(1, 7):
        r = (n + 1) // 2
        for w in product(range(3), repeat=n + 1):
            if not sum(w):
                continue
            res = cuts(list(w))

            def ok(i, j):
                return 4 * sum(w[i + 1 :]) * sum(w[n - j :]) <= sum(w[: i + 1]) * sum(
                    w[: n - j]
                )

            need(res["feasible"] == all(ok(j, j) for j in range(n)))
            if res["feasible"]:
                best = min(
                    sum(p)
                    for p in product((0, 1), repeat=r)
                    if all(
                        ok(max([-1] + [k for k in range(j + 1) if p[k]]), j)
                        for j in range(r)
                    )
                )
                need(res["rank_at_least"] == max(1, 2 * best))
            ct += 1
    print("integer cut and mark schedules checked:", ct)


def amplitude(a, z):
    # Solve the outgoing, finite positive-energy Lippmann-Schwinger matrix.
    # Recover the real effective range from the inverse amplitude without
    # differentiating a threshold linear system.
    mp.mp.dps = 110
    half = mp.mpf("0.5")

    def num(x):
        return mp.mpf(str(x.evalf(120)))

    mat = mp.matrix([[num(c) for c in row] for row in a.tolist()])
    vec = mp.matrix([num(c) for c in z])
    h = [
        2 * mp.sqrt(2) / mp.pi * mp.gamma(j + half) / mp.factorial(j) for j in range(4)
    ]
    norm = sum(mp.sqrt(h[i]) * vec[i] for i in range(4))
    alpha = [mp.sqrt(h[i]) * vec[i] / norm for i in range(4)]
    w = [4 * mp.sqrt(2) * mp.factorial(j) / mp.gamma(j + half) for j in range(4)]
    need(all(abs(w[j] * h[j] - 16 / mp.pi) < mp.mpf("1e-98") for j in range(4)))
    expect = w[-1] - sum((w[j + 1] - w[j]) * sum(alpha[: j + 1]) ** 2 for j in range(3))
    # Convert to powers of x^2 using Rodrigues coefficients
    U = mp.matrix(4)
    for i in range(4):
        for j in range(i + 1):
            U[i, j] = mp.sqrt(h[i]) * mp.binomial(i, j) * (-2) ** j / mp.rf(half, j)
    C = -U.T * mat * U

    def run(e):
        s = mp.mpf(10) ** (-e)
        k = mp.sqrt(s)
        m0 = mp.sqrt(mp.pi / 8)
        rows = [-m0 + mp.pi * k * mp.exp(-2 * s) * (mp.erfi(mp.sqrt(2 * s)) - 1j) / 2]
        for i in range(1, 7):
            rows.append(s * rows[-1] - m0 * mp.rf(half, i) / 2**i)
        H = mp.matrix([[rows[i + j] for j in range(4)] for i in range(4)])
        v = mp.matrix([s**j for j in range(4)])
        tau_v = mp.lu_solve(mp.eye(4) - C * H, C * v)
        amp = -2 * mp.exp(2 * s) / (mp.pi * (v.T * tau_v)[0])
        need(abs(amp.imag + k) < mp.mpf("1e-86"))
        return 2 * amp.real / s

    print("spectral effective range:", mp.nstr(expect, 32))
    for e in (9, 18, 36):
        actual = run(e)
        err = abs(actual - expect)
        need(err < 10000 * mp.mpf(10) ** (-e))
        print("k^2 = 1e-" + str(e), "absolute difference:", mp.nstr(err, 8))


if __name__ == "__main__":
    a, z = sample()
    thresholds()
    exhaustive()
    amplitude(a, z)
