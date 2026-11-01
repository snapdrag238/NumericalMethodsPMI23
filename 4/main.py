import math
import os
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np


@dataclass
class Segment:
    """Клас для представлення числового відрізка [a, b]."""

    a: float
    b: float

    def __post_init__(self):
        if self.a >= self.b:
            raise ValueError(
                f"Некоректний відрізок [{self.a}, {self.b}]: ліва межа a має бути меншою за b."
            )

    @property
    def length(self) -> float:
        """Довжина відрізка (b - a)."""
        return self.b - self.a


def build_equidistant_nodes(seg: Segment, n: int) -> np.ndarray:
    """
    Побудова (n + 1) рівновіддалених вузлів на відрізку [a, b]:
    x_i = a + i * h, de h = (b - a) / n, i = 0, ..., n.
    """
    if n < 1:
        raise ValueError("Степінь полінома n має бути не менше 1.")
    return np.linspace(seg.a, seg.b, n + 1)


def build_chebyshev_nodes(seg: Segment, n: int) -> np.ndarray:
    """
    Побудова (n + 1) вузлів Чебишева на відрізку [a, b]:
    x_k = (a + b)/2 + (b - a)/2 * cos((2k + 1) * pi / (2 * (n + 1))), k = 0, ..., n.
    """
    if n < 1:
        raise ValueError("Степінь полінома n має бути не менше 1.")
    k = np.arange(n + 1)
    mid = (seg.a + seg.b) / 2.0
    half_len = seg.length / 2.0
    return mid + half_len * np.cos((2 * k + 1) * np.pi / (2 * (n + 1)))


def compute_divided_differences(x_nodes: np.ndarray, y_nodes: np.ndarray) -> np.ndarray:
    """
    Обчислення таблиці розділених різниць для вузлів (x_i, y_i).
    Повертає верхньотрикутну матрицю розміру (n+1) x (n+1):
      table[i, 0] = y_i = f[x_i]
      table[i, j] = f[x_i, ..., x_{i+j}] =
                    (table[i+1, j-1] - table[i, j-1]) / (x_{i+j} - x_i)
    """
    n = len(x_nodes)
    table = np.zeros((n, n), dtype=float)
    table[:, 0] = y_nodes

    for j in range(1, n):
        for i in range(n - j):
            table[i, j] = (table[i + 1, j - 1] - table[i, j - 1]) / (
                x_nodes[i + j] - x_nodes[i]
            )
    return table


def evaluate_lagrange(
    x_nodes: np.ndarray, y_nodes: np.ndarray, x: float | np.ndarray
) -> float | np.ndarray:
    """
    Обчислення значення інтерполяційного полінома у формі Лагранжа:
    L_n(x) = sum_{i=0}^n y_i * l_i(x),
    де l_i(x) = prod_{j != i} (x - x_j) / (x_i - x_j).

    Підтримує як скалярні аргументи x, так і масиви numpy будь-якої розмірності.
    """
    is_scalar = np.isscalar(x)
    x_arr = np.atleast_1d(x)
    n = len(x_nodes)
    result = np.zeros_like(x_arr, dtype=float)

    for i in range(n):
        basis = np.full_like(x_arr, y_nodes[i], dtype=float)
        for j in range(n):
            if i != j:
                basis *= (x_arr - x_nodes[j]) / (x_nodes[i] - x_nodes[j])
        result += basis

    return float(result[0]) if is_scalar else result


def evaluate_newton_horner(
    x_nodes: np.ndarray, div_diff_row0: np.ndarray, x: float | np.ndarray
) -> float | np.ndarray:
    """
    Обчислення значення інтерполяційного полінома у формі Ньютона
    за схемою Горнера:
      P_n(x) = c_0 + (x - x_0)*(c_1 + (x - x_1)*(... + (x - x_{n-1})*c_n)...)
    де c_k = f[x_0, ..., x_k] = div_diff_row0[k].

    Підтримує як скалярні x, так і масиви numpy.
    """
    is_scalar = np.isscalar(x)
    x_arr = np.atleast_1d(x)
    n = len(div_diff_row0)

    result = np.full_like(x_arr, div_diff_row0[-1], dtype=float)
    for i in range(n - 2, -1, -1):
        result = result * (x_arr - x_nodes[i]) + div_diff_row0[i]

    return float(result[0]) if is_scalar else result


def compute_omega(x_nodes: np.ndarray, x: float | np.ndarray) -> float | np.ndarray:
    """
    Обчислення значення вузлового полінома:
    omega_{n+1}(x) = prod_{i=0}^n (x - x_i).
    """
    is_scalar = np.isscalar(x)
    x_arr = np.atleast_1d(x)
    res = np.ones_like(x_arr, dtype=float)
    for x_i in x_nodes:
        res *= x_arr - x_i
    return float(res[0]) if is_scalar else res


def compute_theoretical_error(
    seg: Segment,
    n: int,
    x_nodes: np.ndarray,
    d_np1_f,
    x_star: float,
    num_grid: int = 10001,
) -> tuple[float, float, float]:
    """
    Обчислення теоретичної оцінки похибки:
    R_{n}(x*) = (M_{n+1} / (n+1)!) * |omega_{n+1}(x*)|,
    де M_{n+1} = max_{x in [a, b]} |f^{(n+1)}(x)| (обчислюється на дрібній сітці).

    Повертає кортеж:
      (M_np1, |omega_{n+1}(x*)|, R_theor)
    """
    fine_grid = np.linspace(seg.a, seg.b, num_grid)
    deriv_vals = np.abs(d_np1_f(fine_grid))
    m_np1 = float(np.max(deriv_vals))

    omega_val = abs(float(compute_omega(x_nodes, x_star)))
    factorial_np1 = math.factorial(n + 1)
    theor_bound = (m_np1 / factorial_np1) * omega_val

    return m_np1, omega_val, theor_bound


def print_divided_differences_table(
    x_nodes: np.ndarray, y_nodes: np.ndarray, table: np.ndarray
):
    """
    Форматований друк таблиці розділених різниць у консоль.
    """
    n = len(x_nodes)
    col_headers = ["i", "x_i", "f(x_i)"] + [f"{k}-й пор." for k in range(1, n)]

    col_w_idx = 4
    col_w_x = 10
    col_w_val = 15

    header_str = (
        f"{col_headers[0]:^{col_w_idx}} | "
        f"{col_headers[1]:^{col_w_x}} | "
        f"{col_headers[2]:^{col_w_val}}"
    )
    for h in col_headers[3:]:
        header_str += f" | {h:^{col_w_val}}"

    sep = "-" * len(header_str)
    print(sep)
    print(header_str)
    print(sep)

    for i in range(n):
        row_str = (
            f"{i:^{col_w_idx}} | "
            f"{x_nodes[i]:^{col_w_x}.4f} | "
            f"{y_nodes[i]:^{col_w_val}.7f}"
        )
        for j in range(1, n - i):
            val = table[i, j]
            row_str += f" | {val:^{col_w_val}.7f}"
        for _ in range(n - i, n):
            row_str += f" | {'':^{col_w_val}}"
        print(row_str)

    print(sep)


def run_variant_15_task1():
    """
    Варіант 15, Пункт 1:
      Функція: f(x) = sin(2x)
      Відрізок: [0; 1]
      Степінь полінома: n = 4
      Точка оцінки: x* = 0.15
    """
    print(" ЧАСТИНА 1: ІНТЕРПОЛЯЦІЯ ФУНКЦІЇ f(x) = sin(2x) ТА ОЦІНКА ПОХИБКИ")

    f = lambda x: np.sin(2.0 * x)
    d5_f = lambda x: 32.0 * np.cos(2.0 * x)

    seg = Segment(0.0, 1.0)
    n = 4
    x_star = 0.15

    print("Функція               : f(x) = sin(2x)")
    print(f"Відрізок [a; b]       : [{seg.a}; {seg.b}]")
    print(f"Степінь полінома n    : {n}")
    print(f"Кількість вузлів (n+1): {n + 1}")
    print(f"Точка інтерполяції x* : {x_star}\n")

    # 1. Побудова рівновіддалених вузлів та таблиці розділених різниць
    x_nodes = build_equidistant_nodes(seg, n)
    y_nodes = f(x_nodes)
    h = seg.length / n

    print(f"Крок сітки h = (b - a) / n = {h:.4f}")
    print(f"Вузли x_i: {np.array2string(x_nodes, precision=4)}")
    print(f"Значення y_i = f(x_i): {np.array2string(y_nodes, precision=7)}\n")

    dd_table = compute_divided_differences(x_nodes, y_nodes)
    print("ТАБЛИЦЯ РОЗДІЛЕНИХ РІЗНИЦЬ:")
    print_divided_differences_table(x_nodes, y_nodes, dd_table)

    # 2. Обчислення значення інтерполяційного полінома у точці x* двома способами
    val_lagrange = evaluate_lagrange(x_nodes, y_nodes, x_star)
    val_newton = evaluate_newton_horner(x_nodes, dd_table[0, :], x_star)
    val_exact = float(f(x_star))
    diff_methods = abs(val_lagrange - val_newton)

    print("\nОБЧИСЛЕННЯ ЗНАЧЕННЯ ПОЛІНОМА У ТОЧЦІ x* = 0.15:")
    print(f"  Точне значення функції f(x*)         : {val_exact:.10f}")
    print(f"  За формулою Лагранжа L_4(x*)         : {val_lagrange:.10f}")
    print(f"  За формулою Ньютона (Горнер) P_4(x*) : {val_newton:.10f}")
    print(f"  Різниця між обома способами          : {diff_methods:.2e}")

    if diff_methods < 1e-12:
        print(
            "  -> ВИСНОВОК: Значення поліномів Лагранжа і Ньютона повністю збігаються!"
        )
    else:
        print("  -> УВАГА: Різниця перевищує машинну точність.")

    # 3. Обчислення фактичної похибки та теоретичної оцінки
    actual_error = abs(val_exact - val_newton)
    m5, omega_val, theor_bound = compute_theoretical_error(
        seg, n, x_nodes, d5_f, x_star
    )

    print("\nОЦІНКА ТА ВЕРИФІКАЦІЯ ПОХИБКИ:")
    print("  Аналітична 5-та похідна              : f^(5)(x) = 32 * cos(2x)")
    print(f"  Максимум |f^(5)(x)| на [0; 1] (M_5)  : {m5:.6f}  (досягається при x = 0)")
    print(f"  Значення |omega_5(x*)|               : {omega_val:.8e}")
    print(f"  Фактична похибка |f(x*) - P_4(x*)|   : {actual_error:.8e}")
    print(f"  Теоретична оцінка R_theor(x*)        : {theor_bound:.8e}")

    inequality_satisfied = actual_error <= theor_bound
    print(
        f"  Перевірка |f(x*) - P_4(x*)| <= R_theor: "
        f"{'ВИКОНУЄТЬСЯ (True)' if inequality_satisfied else 'НЕ ВИКОНУЄТЬСЯ (False)'}"
    )
    print("\n", "=" * 90, "\n")


def run_variant_15_task2(save_fig: bool = True, show_fig: bool = True):
    """
    Варіант 15, Пункт 2:
      Функція: g(x) = sqrt(1.05 + x)
      Відрізок: [-1; 1]
      Степені полінома: n = 5, 10, 15, 20
      Сітка: 1001 точка
      Графіки: g(x) та P_10(x)
      Висновок: Феномен Рунге
    """
    print(
        " ЧАСТИНА 2: ПОРІВНЯННЯ ІНТЕРПОЛЯЦІЇ НА РІВНОВІДДАЛЕНИХ ТА ЧЕБИШОВСЬКИХ ВУЗЛАХ"
    )

    g = lambda x: np.sqrt(1.05 + x)
    seg = Segment(-1.0, 1.0)
    degrees = [5, 10, 15, 20]
    num_grid_points = 1001
    fine_grid = np.linspace(seg.a, seg.b, num_grid_points)
    exact_fine = g(fine_grid)

    print("Функція        : g(x) = sqrt(1.05 + x)")
    print(f"Відрізок [a; b]: [{seg.a}; {seg.b}]")
    print(f"Степені n      : {degrees}")
    print(f"Кількість контрольних точок сітки: {num_grid_points}\n")

    # 4. Побудова поліномів та обчислення похибок на сітці з 1001 точки
    errors_equidistant = []
    errors_chebyshev = []

    poly_eq_10 = None
    poly_ch_10 = None
    nodes_eq_10 = None
    nodes_ch_10 = None

    for n in degrees:
        # Рівновіддалені вузли
        x_eq = build_equidistant_nodes(seg, n)
        y_eq = g(x_eq)
        dd_eq = compute_divided_differences(x_eq, y_eq)
        p_eq = evaluate_newton_horner(x_eq, dd_eq[0, :], fine_grid)
        max_err_eq = float(np.max(np.abs(exact_fine - p_eq)))
        errors_equidistant.append(max_err_eq)

        # Вузли Чебишева
        x_ch = build_chebyshev_nodes(seg, n)
        y_ch = g(x_ch)
        dd_ch = compute_divided_differences(x_ch, y_ch)
        p_ch = evaluate_newton_horner(x_ch, dd_ch[0, :], fine_grid)
        max_err_ch = float(np.max(np.abs(exact_fine - p_ch)))
        errors_chebyshev.append(max_err_ch)

        if n == 10:
            poly_eq_10 = p_eq
            poly_ch_10 = p_ch
            nodes_eq_10 = x_eq
            nodes_ch_10 = x_ch

    # Виведення підсумкової таблиці похибок
    print("ТАБЛИЦЯ МАКСИМАЛЬНИХ ПОХИБОК max |g(x) - P_n(x)| НА СІТЦІ З 1001 ТОЧКИ:")
    header = (
        f"{'Степінь n':^11} | {'Рівновіддалені вузли':^22} | {'Вузли Чебишева':^20} | "
        f"{'Співвідношення Err_eq / Err_ch':^30}"
    )
    sep = "-" * len(header)
    print(sep)
    print(header)
    print(sep)
    for n, err_eq, err_ch in zip(degrees, errors_equidistant, errors_chebyshev):
        ratio = err_eq / err_ch if err_ch > 0 else float("inf")
        print(f"{n:^11} | {err_eq:^22.6e} | {err_ch:^20.6e} | {ratio:^30.2f}")
    print(sep)

    # 5. Побудова графіків для n = 10
    print("\nПобудова графіків g(x) та інтерполяційних поліномів P_10(x)...")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), dpi=100)

    # Верхній графік: функції та поліноми
    ax1.plot(
        fine_grid, exact_fine, label=r"$g(x) = \sqrt{1.05 + x}$", color="black", lw=2
    )
    ax1.plot(
        fine_grid,
        poly_eq_10,
        "--",
        label=r"$P_{10}(x)$ (рівновіддалені вузли)",
        color="crimson",
        lw=1.6,
    )
    ax1.plot(
        fine_grid,
        poly_ch_10,
        "-.",
        label=r"$P_{10}(x)$ (вузли Чебишева)",
        color="royalblue",
        lw=1.6,
    )
    ax1.scatter(
        nodes_eq_10,
        g(nodes_eq_10),
        color="crimson",
        s=32,
        zorder=5,
        label="Рівновіддалені вузли (n=10)",
    )
    ax1.scatter(
        nodes_ch_10,
        g(nodes_ch_10),
        color="royalblue",
        s=32,
        zorder=5,
        marker="^",
        label="Вузли Чебишева (n=10)",
    )
    ax1.set_title(
        r"Інтерполяція функції $g(x) = \sqrt{1.05 + x}$ поліномами степеня $n = 10$",
        fontsize=12,
    )
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.grid(True, linestyle=":", alpha=0.6)
    ax1.legend(loc="upper left")

    # Нижній графік: криві абсолютної похибки (на логарифмічній шкалі)
    err_curve_eq = np.abs(exact_fine - poly_eq_10)
    err_curve_ch = np.abs(exact_fine - poly_ch_10)

    ax2.semilogy(
        fine_grid,
        err_curve_eq,
        label=r"Похибка $|g(x) - P_{10}^{\mathrm{eq}}(x)|$",
        color="crimson",
        lw=1.6,
    )
    ax2.semilogy(
        fine_grid,
        err_curve_ch,
        label=r"Похибка $|g(x) - P_{10}^{\mathrm{cheb}}(x)|$",
        color="royalblue",
        lw=1.6,
    )
    ax2.set_title(
        r"Розподіл похибки $|g(x) - P_{10}(x)|$ на відрізку $[-1; 1]$ (лог. шкала)",
        fontsize=12,
    )
    ax2.set_xlabel("x")
    ax2.set_ylabel("Абсолютна похибка (log шкала)")
    ax2.grid(True, linestyle=":", alpha=0.6, which="both")
    ax2.legend(loc="lower center")

    plt.tight_layout()

    save_path = os.path.join(os.path.dirname(__file__), "runge_phenomenon_n10.png")
    if save_fig:
        plt.savefig(save_path)
        print(f"Графік успішно збережено у файл: {save_path}")

    if show_fig:
        try:
            plt.show()
        except Exception as e:
            print(f"Не вдалося відобразити інтерактивне вікно: {e}")


if __name__ == "__main__":
    run_variant_15_task1()
    run_variant_15_task2(save_fig=True, show_fig=True)
