import math

import matplotlib.pyplot as plt

# ---------- Варіант 15: y' = y/(1+x) + 1, y(0) = 1, x in [0; 1] ----------
X0, Y0, LENGTH = 0.0, 1.0, 1.0


def f(x, y):
    return y / (1 + x) + 1


def exact(x):
    # точний розв'язок: y = (1 + x)(ln(1 + x) + 1)
    return (1 + x) * (math.log(1 + x) + 1)


def rk4_coeffs(f, x, y, h):
    k1 = f(x, y)
    k2 = f(x + h / 2, y + h / 2 * k1)
    k3 = f(x + h / 2, y + h / 2 * k2)
    k4 = f(x + h, y + h * k3)
    return k1, k2, k3, k4


def euler(f, x0, y0, h, n):
    """Метод Ейлера (p = 1)."""
    xs, ys = [x0], [y0]
    for k in range(n):
        ys.append(ys[-1] + h * f(xs[-1], ys[-1]))
        xs.append(x0 + (k + 1) * h)
    return xs, ys


def runge_kutta4(f, x0, y0, h, n):
    """Метод Рунге-Кутта 4-го порядку (p = 4)."""
    xs, ys = [x0], [y0]
    for k in range(n):
        k1, k2, k3, k4 = rk4_coeffs(f, xs[-1], ys[-1], h)
        ys.append(ys[-1] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        xs.append(x0 + (k + 1) * h)
    return xs, ys


def main():
    h1, h2 = 0.1, 0.05
    n1, n2 = round(LENGTH / h1), round(LENGTH / h2)
    methods = [("Ейлер", euler, 1), ("Рунге-Кутта 4", runge_kutta4, 4)]

    # 1. таблиці розв'язків з кроком h = 0.1
    res_h1, res_h2 = {}, {}
    for name, method, _ in methods:
        xs, ys = method(f, X0, Y0, h1, n1)
        res_h1[name] = (xs, ys)
        res_h2[name] = method(f, X0, Y0, h2, n2)
        print(f"\nМетод: {name}, h = {h1}")
        print(f"{'k':>2} {'x_k':>6} {'y_k':>12}")
        for k, (x, y) in enumerate(zip(xs, ys)):
            print(f"{k:>2} {x:>6.2f} {y:>12.6f}")

    # 2. Перший крок (для ручної перевірки)
    print(f"\nПерший крок, h = {h1}")
    k_eu = f(X0, Y0)
    print(
        f"Ейлер: f(x0,y0) = {k_eu:.6f}; y1 = {Y0:.6f} + {h1}*{k_eu:.6f} = {res_h1['Ейлер'][1][1]:.6f}"
    )
    k1, k2, k3, k4 = rk4_coeffs(f, X0, Y0, h1)
    print(
        f"РК4: k1 = {k1:.6f}, k2 = {k2:.6f}, k3 = {k3:.6f}, k4 = {k4:.6f}; y1 = {res_h1['Рунге-Кутта 4'][1][1]:.6f}"
    )

    # 3. оцінка похибки за правилом Рунге
    print(f"\nОцінка похибки y({X0 + LENGTH}) за правилом Рунге (h = {h1}, h/2 = {h2})")
    y_ex = exact(X0 + LENGTH)
    for name, _, p in methods:
        y_h = res_h1[name][1][-1]
        y_h2 = res_h2[name][1][-1]
        est = abs(y_h2 - y_h) / (2**p - 1)
        real = abs(y_h2 - y_ex)
        print(f"{name}: y(h) = {y_h:.8f}, y(h/2) = {y_h2:.8f}, p = {p}")
        print(f"   оцінка Рунге = {est:.3e}, фактична похибка y(h/2) = {real:.3e}")

    # 4. фактичні похибки у вузлах та порядок точності
    print(f"\nФактичні похибки у вузлах (h = {h1})")
    print(f"{'x_k':>6} {'y точне':>12} {'|Ейлер-точне|':>15} {'|РК4-точне|':>15}")
    xs = res_h1["Ейлер"][0]
    for k, x in enumerate(xs):
        ex = exact(x)
        e_eu = abs(res_h1["Ейлер"][1][k] - ex)
        e_rk = abs(res_h1["Рунге-Кутта 4"][1][k] - ex)
        print(f"{x:>6.2f} {ex:>12.6f} {e_eu:>15.3e} {e_rk:>15.3e}")

    print(
        f"\nСпостережуваний порядок точності: log2(err(h) / err(h/2)) у x = {X0 + LENGTH}"
    )
    for name, _, p in methods:
        e1 = abs(res_h1[name][1][-1] - y_ex)
        e2 = abs(res_h2[name][1][-1] - y_ex)
        print(f"{name}: {math.log2(e1 / e2):.2f} (теоретичний p = {p})")
    print(
        "Висновок: метод Ейлера має 1-й порядок точності, метод РК4 — 4-й порядок точності."
    )

    # Графіки точного й наближених розв'язків
    x_dense = [X0 + i * LENGTH / 200 for i in range(201)]
    plt.plot(x_dense, [exact(x) for x in x_dense], "k-", label="Точний розв'язок")
    plt.plot(xs, res_h1["Ейлер"][1], "ro--", label="Метод Ейлера (h=0.1)")
    plt.plot(xs, res_h1["Рунге-Кутта 4"][1], "bs:", label="Метод РК4 (h=0.1)")
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title("Чисельне розв'язування задачі Коші (Варіант 15)")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
