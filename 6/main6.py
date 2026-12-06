import math

EPS = 1e-6

VARIANTS = {
    15: (
        lambda x: 1 / (x * (x + 1)),
        1,
        3,
        lambda x: math.log(x / (x + 1)),
        "1/(x(x+1)), [1;3]",
    ),
}


def midpoint(f, a, b, n):
    h = (b - a) / n
    return h * sum(f(a + (i + 0.5) * h) for i in range(n))


def trapezoid(f, a, b, n):
    h = (b - a) / n
    s = (f(a) + f(b)) / 2
    s += sum(f(a + i * h) for i in range(1, n))
    return h * s


def simpson(f, a, b, n):
    if n <= 0 or n % 2 != 0:
        raise ValueError("Для формули Сімпсона n має бути додатним парним числом")
    h = (b - a) / n
    s = f(a) + f(b)
    s += 4 * sum(f(a + i * h) for i in range(1, n, 2))
    s += 2 * sum(f(a + i * h) for i in range(2, n, 2))
    return h / 3 * s


METHODS = [
    ("Середніх прямокутників", midpoint, 2),
    ("Трапецій", trapezoid, 2),
    ("Сімпсона", simpson, 4),
]


def main():
    var = 15
    func, a, b, F, text = VARIANTS[var]
    exact = F(b) - F(a)
    print(f"\nВаріант {var}: I = ∫ {text}")
    print(f"Точне значення: {exact:.10f}")

    calls = [0]

    def f(x):
        calls[0] += 1
        return func(x)

    # 2. Перевірка при n = 4
    print("\nНаближені значення при n = 4:")
    for name, method, p in METHODS:
        print(f"  {name:<24} {method(f, a, b, 4):.10f}")

    # 3-4. Правило Рунге
    summary = []
    for name, method, p in METHODS:
        calls[0] = 0
        print(f"\n=== Формула: {name} (ε = {EPS}) ===")
        print(f"{'n':>8} {'Qn':>16} {'Оцінка похибки':>18}")
        n = 2
        q = method(f, a, b, n)
        print(f"{n:>8} {q:>16.10f} {'-':>18}")
        while True:
            q2 = method(f, a, b, 2 * n)
            err = abs(q2 - q) / (2**p - 1)
            n *= 2
            q = q2
            print(f"{n:>8} {q:>16.10f} {err:>18.3e}")
            if err <= EPS:
                break
        actual_err = abs(exact - q)
        print(f"Остаточне n = {n}, Qn = {q:.10f}")
        print(f"Фактична похибка |I - Qn| = {actual_err:.3e}")
        print(f"Загальна кількість обчислень f: {calls[0]}")
        summary.append((name, n, actual_err, calls[0]))

    print("\n=== Порівняння формул ===")
    print(f"{'Формула':<24} {'n':>6} {'|I - Qn|':>12} {'Обчислень f':>13}")
    for name, n, actual_err, cnt in summary:
        print(f"{name:<24} {n:>6} {actual_err:>12.3e} {cnt:>13}")


if __name__ == "__main__":
    main()
