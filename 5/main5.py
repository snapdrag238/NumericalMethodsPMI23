from math import log2, sqrt

import matplotlib
import matplotlib.pyplot as plt

VARIANTS = {
    15: (
        "sqrt(1+x^2)",
        lambda x: sqrt(1 + x * x),
        lambda x: x / sqrt(1 + x * x),
        lambda x: (1 + x * x) ** -1.5,
        lambda x: (12 * x * x - 3) * (1 + x * x) ** -3.5,
        0,
        2,
        0.65,
    ),
}


def make_grid(a, b, n):
    if n < 1:
        raise ValueError("n має бути >= 1")
    h = (b - a) / n
    return [a + i * h for i in range(n + 1)], h


def thomas(lower, diag, upper, rhs):
    """Метод прогонки для тридіагональної системи."""
    n = len(diag)
    alpha = [0.0] * n
    beta = [0.0] * n
    # прямий хід
    alpha[0] = -upper[0] / diag[0]
    beta[0] = rhs[0] / diag[0]
    for i in range(1, n):
        den = diag[i] + lower[i] * alpha[i - 1]
        alpha[i] = -upper[i] / den if i < n - 1 else 0.0
        beta[i] = (rhs[i] - lower[i] * beta[i - 1]) / den
    # зворотний хід
    x = [0.0] * n
    x[-1] = beta[-1]
    for i in range(n - 2, -1, -1):
        x[i] = alpha[i] * x[i + 1] + beta[i]
    return x


def find_interval(xs, h, x):
    n = len(xs) - 1
    return max(0, min(n - 1, int((x - xs[0]) / h)))


def linear_spline(xs, ys):
    h = (xs[-1] - xs[0]) / (len(xs) - 1)

    def s(x):
        i = find_interval(xs, h, x)
        return ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / h

    return s


def cubic_spline(xs, ys, kind="natural", d0=None, dn=None):
    """kind = 'natural'  : s''(a) = s''(b) = 0
       kind = 'clamped'  : s'(a) = d0, s'(b) = dn
    Повертає (функція s, список моментів M)."""
    n = len(xs) - 1
    h = (xs[-1] - xs[0]) / n
    c = 6.0 / h**2

    # Система: M_{i-1} + 4 M_i + M_{i+1} = 6/h^2 (y_{i+1} - 2y_i + y_{i-1})
    m = n + 1
    lower, diag, upper, rhs = [1.0] * m, [4.0] * m, [1.0] * m, [0.0] * m
    for i in range(1, n):
        rhs[i] = c * (ys[i + 1] - 2 * ys[i] + ys[i - 1])

    if kind == "natural":
        diag[0] = diag[n] = 1.0
        upper[0] = lower[n] = 0.0
    elif kind == "clamped":
        diag[0] = diag[n] = 2.0
        rhs[0] = 6.0 / h * ((ys[1] - ys[0]) / h - d0)
        rhs[n] = 6.0 / h * (dn - (ys[n] - ys[n - 1]) / h)
    else:
        raise ValueError("kind must be 'natural' or 'clamped'")

    M = thomas(lower, diag, upper, rhs)

    def s(x):
        i = find_interval(xs, h, x)
        xl, xr = xs[i], xs[i + 1]
        return (
            M[i] * (xr - x) ** 3 / (6 * h)
            + M[i + 1] * (x - xl) ** 3 / (6 * h)
            + (ys[i] - M[i] * h * h / 6) * (xr - x) / h
            + (ys[i + 1] - M[i + 1] * h * h / 6) * (x - xl) / h
        )

    return s, M


def grid_max(func, a, b, pts=1001):
    step = (b - a) / (pts - 1)
    return max(abs(func(a + k * step)) for k in range(pts))


def build_all(f, df, a, b, n):
    xs, h = make_grid(a, b, n)
    ys = [f(x) for x in xs]
    s1 = linear_spline(xs, ys)
    s2, M2m = cubic_spline(xs, ys, "natural")
    s3, M3m = cubic_spline(xs, ys, "clamped", df(a), df(b))
    return xs, ys, h, s1, s2, s3, M2m, M3m


def solve_variant(v, name, f, df, d2f, d4f, a, b, xstar):
    if a >= b:
        raise ValueError("Має бути a < b")
    print(f"Варіант {v}: f(x) = {name}, [{a}; {b}], x* = {xstar}\n")

    # ---- 1. Таблиця для n = 4 ----
    n = 4
    xs, ys, h, s1, s2, s3, Mn, Mc = build_all(f, df, a, b, n)
    print(f"1) Таблиця значень (n = {n}, h = {h:g})")
    print(f"{'i':>3} {'x_i':>12} {'y_i = f(x_i)':>18}")
    for i in range(n + 1):
        print(f"{i:>3} {xs[i]:>12.6f} {ys[i]:>18.10f}")

    fx = f(xstar)
    M2 = grid_max(d2f, a, b, pts=20001)
    M4 = grid_max(d4f, a, b, pts=20001)

    v1 = s1(xstar)
    print("\n2) Лінійний сплайн")
    print(f"   f(x*)  = {fx:.10f}")
    print(f"   s1(x*) = {v1:.10f}")
    print(f"   |f(x*) - s1(x*)|   = {abs(fx - v1):.3e}")
    print(f"   оцінка M2*h^2/8    = {M2 * h * h / 8:.3e}   (M2 = {M2:.6f})")

    v2 = s2(xstar)
    print("\n3) Природний кубічний сплайн (s''(a) = s''(b) = 0)")
    print("   Моменти M_i = s''(x_i): " + ", ".join(f"{m:.6f}" for m in Mn))
    print(f"   s(x*) = {v2:.10f}")
    print(f"   |f(x*) - s(x*)|    = {abs(fx - v2):.3e}")

    v3 = s3(xstar)
    print("\n4) Кубічний сплайн із заданим нахилом (s'(a) = f'(a), s'(b) = f'(b))")
    print(f"   f'(a) = {df(a):.10f},  f'(b) = {df(b):.10f}")
    print("   Моменти M_i = s''(x_i): " + ", ".join(f"{m:.6f}" for m in Mc))
    print(f"   s(x*) = {v3:.10f}")
    print(f"   |f(x*) - s(x*)|    = {abs(fx - v3):.3e}")
    print(f"   оцінка 5/384*M4*h^4 = {5 / 384 * M4 * h**4:.3e}   (M4 = {M4:.6f})")

    print("\n5) max|f(x) - s(x)| на сітці з 1001 точки")
    print(f"{'n':>4} {'h':>10} {'лінійний':>13} {'природний':>13} {'з нахилом':>13}")
    ns = [4, 8, 16]
    errs = []
    for nn in ns:
        _, _, hh, t1, t2, t3, _, _ = build_all(f, df, a, b, nn)
        row = [grid_max(lambda x, t=t: f(x) - t(x), a, b) for t in (t1, t2, t3)]
        errs.append(row)
        print(f"{nn:>4} {hh:>10.5f} {row[0]:>13.3e} {row[1]:>13.3e} {row[2]:>13.3e}")

    print("\nЕмпіричний порядок збіжності p = log2(E_n / E_2n):")
    print(f"{'n -> 2n':>9} {'лінійний':>10} {'природний':>10} {'з нахилом':>10}")
    orders = []
    for k in range(len(ns) - 1):
        p = [
            log2(errs[k][j] / errs[k + 1][j]) if errs[k + 1][j] > 0 else float("inf")
            for j in range(3)
        ]
        orders.append(p)
        print(f"{ns[k]:>3}->{ns[k + 1]:<4} {p[0]:>10.2f} {p[1]:>10.2f} {p[2]:>10.2f}")
    avg = [sum(o[j] for o in orders) / len(orders) for j in range(3)]
    print("\nВисновок: при подвоєнні n похибка лінійного сплайна зменшується приблизно")
    print(
        f"у 2^{avg[0]:.1f} разів (O(h^2)), природного кубічного - у 2^{avg[1]:.1f} "
        f"(O(h^2) через\nкраєві умови s''=0, якщо f''(a), f''(b) != 0), кубічного із заданим "
        f"нахилом -\nу 2^{avg[2]:.1f} разів (O(h^4))."
    )

    pts = 600
    gx = [a + (b - a) * k / (pts - 1) for k in range(pts)]
    plt.figure(figsize=(9, 5.5))
    plt.plot(gx, [f(x) for x in gx], "k", lw=2, label=f"f(x) = {name}")
    plt.plot(gx, [s1(x) for x in gx], "--", label="лінійний сплайн")
    plt.plot(gx, [s2(x) for x in gx], "-.", label="природний кубічний")
    plt.plot(gx, [s3(x) for x in gx], ":", lw=2, label="кубічний із заданим нахилом")
    plt.plot(xs, ys, "ro", label="вузли")
    plt.axvline(xstar, color="gray", lw=0.7)
    plt.title(f"Варіант {v}: інтерполяція сплайнами, n = 4")
    plt.xlabel("x")
    plt.ylabel("y")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"splines_variant{v}.png", dpi=150)
    print(f"\nГрафік збережено: splines_variant{v}.png")
    if matplotlib.get_backend().lower() != "agg":
        plt.show()


def main():
    if len(VARIANTS) == 1:
        v = next(iter(VARIANTS))
    else:
        try:
            v = int(input(f"Номер варіанта ({', '.join(map(str, VARIANTS))}): "))
        except ValueError:
            print("Номер варіанта має бути цілим числом")
            return
        if v not in VARIANTS:
            print(f"Невірний номер варіанта. Доступні: {', '.join(map(str, VARIANTS))}")
            return

    solve_variant(v, *VARIANTS[v])


if __name__ == "__main__":
    main()
