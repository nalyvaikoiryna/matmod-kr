import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
def rhs(t, state, a, b , k , m, eps):

    x, y = state[0], state[1]
    dxdt = a/(y+eps)-k*x
    dydt = b*x - m*y
    return [dxdt, dydt]
def plot_tsh(t, x, x_eq):
    plt.figure(figsize=(8, 4))

    # Крива: горизонтальна вісь — час, вертикальна — ТТГ
    plt.plot(t, x, label="ТТГ")

    # Горизонтальна лінія рівноважної концентрації
    plt.axhline(y=x_eq, linestyle="--", color="gray",
                label="Рівновага")

    # Підписи осей та назва
    plt.xlabel("Час, дні (доби)")
    plt.ylabel("ТТГ, мМО/л")
    plt.title("Динаміка ТТГ")

    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    # plt.xlim(20, 70)
    # plt.ylim(-0.005, 0.005)
    plt.savefig("tsh_dynamics.png")
def plot_t4(t, y, y_eq):
    plt.figure(figsize=(8, 4))

    # Крива: горизонтальна вісь — час, вертикальна — Т4
    plt.plot(t, y, label="Т4")

    # Горизонтальна лінія рівноважної концентрації
    plt.axhline(y=y_eq, linestyle="--", color="gray",
                label="Рівновага")

    # Підписи осей та назва
    plt.xlabel("Час, дні (доби)")
    plt.ylabel("Вільний Т4, пмоль/л")
    plt.title("Динаміка Т4")

    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    plt.savefig("t4_dynamics.png")
def plot_deviation(t, values, eq_value, ylabel, title, path=None):
    # Від кожного значення концентрації відніми рівноважне
    deviation = values - eq_value

    plt.figure(figsize=(8, 4))

    # Побудуй відхилення залежно від часу
    plt.plot(t, deviation, label="Відхилення")

    # Яке відхилення відповідає рівновазі?
    plt.axhline(y=0, linestyle="--", color="gray",
                label="Рівновага")

    plt.xlabel("Час, доби")
    plt.ylabel(ylabel)
    plt.title(title)

    plt.legend()
    plt.grid(True)
    plt.tight_layout()


    plt.savefig(path if path else f"{title.replace(' ', '_').lower()}.png")
def plot_trajectory(initial_state, x, y, x_eq, y_eq, path=None):



    plt.figure(figsize=(8, 4))


    plt.plot(x, y, label="Траєкторія")


    plt.scatter(x_eq, y_eq, color="red", label="Рівновага", zorder=5)
    plt.scatter(initial_state[0], initial_state[1],
            color="green", label="Початковий стан", zorder=5)
    plt.xlabel("ТТГ, мМО/л")
    plt.ylabel("Вільний Т4, пмоль/л")
    plt.title("Траєкторія")

    plt.legend()
    plt.grid(True)
    plt.tight_layout()


    plt.savefig(path if path else f"trajectory.png")

def plot_phase_portrait(initial_states, x_eq, y_eq, path=None):
    plt.figure(figsize=(8, 5))

    for state0 in initial_states:
        # Окремий розв’язок для поточного початкового стану
        sol = solve_ivp(
            rhs,
            t_span,
            state0,                  # поточний початковий стан
            args=(a, b, k, m, eps),
            t_eval=t_eval,
            method="RK45",
            rtol=1e-9,
            atol=1e-11,
            max_step=1
        )

        # Горизонтальна вісь — ТТГ, вертикальна — Т4
        plt.plot(
            sol.y[0], sol.y[1],
            label=f"Початковий стан: ({state0[0]}; {state0[1]})"
        )

        # Познач початкову точку цієї траєкторії
        plt.scatter(state0[0], state0[1], color="black", s=25, zorder=5)

    # Спільну рівновагу позначаємо один раз після циклу
    plt.scatter(
        x_eq, y_eq,
        color="red", label="Рівновага", zorder=6
    )

    plt.xlabel("ТТГ, мМО/л")
    plt.ylabel("Вільний Т4, пмоль/л")
    plt.title("Фазові траєкторії для різних початкових станів")

    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(path if path else "phase_portrait.png")
    plt.show()
def rk4_step(t, state, h, a, b, k, m, eps):
    state = np.asarray(state, dtype=float)

    K1 = np.asarray(rhs(t, state, a, b, k, m, eps), dtype=float)

    # Середина кроку: використовуємо K1
    K2 = np.asarray(rhs(t + h/2, state + h/2 * K1, a, b, k, m, eps), dtype=float)

    # Середина кроку: використовуємо K2
    K3 = np.asarray(rhs(t + h/2, state + h/2 * K2, a, b, k, m, eps), dtype=float)

    # Кінець кроку: використовуємо K3
    K4 = np.asarray(rhs(t + h, state + h * K3, a, b, k, m, eps), dtype=float)

    # Зважена сума чотирьох оцінок
    next_state = state + (h/6) * (K1 + 2*K2 + 2*K3 + K4)

    return next_state
def rk4_solve(t_span, initial_state, n_steps, a, b, k, m, eps):
    t_start, t_end = t_span

    # Довжина проміжку, поділена на кількість кроків
    h = (t_end - t_start) / n_steps

    t = np.linspace(t_start, t_end, n_steps + 1)
    states = np.zeros((n_steps + 1, len(initial_state)))

    # Початковий стан
    states[0] = initial_state

    for i in range(n_steps):
        # Передай поточний час і поточний стан
        states[i + 1] = rk4_step(
            t[i], states[i], h, a, b, k, m, eps
        )

    return t, states
def compare_solutions(t_rk4, states_rk4, sol):
        assert np.allclose(t_rk4, sol.t), "Часові сітки різні"

        diff_x = states_rk4[:, 0] - sol.y[0]
        diff_y = states_rk4[:, 1] - sol.y[1]

        max_diff_x = np.max(np.abs(diff_x))
        max_diff_y = np.max(np.abs(diff_y))

        print("Максимальна розбіжність ТТГ, мМО/л:", max_diff_x)
        print("Максимальна розбіжність Т4, пмоль/л:", max_diff_y)

        return diff_x, diff_y
def estimate_rk4_order(t_span, initial_state, n_steps,
                       a, b, k, m, eps):
    t1, z1 = rk4_solve(
        t_span, initial_state, n_steps, a, b, k, m, eps
    )
    t2, z2 = rk4_solve(
        t_span, initial_state, n_steps * 2, a, b, k, m, eps
    )
    t4, z4 = rk4_solve(
        t_span, initial_state, n_steps * 4, a, b, k, m, eps
    )

    z2_common = z2[::2]
    z4_common = z4[::4]

    D1 = np.max(np.abs(z1 - z2_common), axis=0)
    D2 = np.max(np.abs(z2_common - z4_common), axis=0)
    p = np.log2(D1 / D2)

    return D1, D2, p
def plot_time_series_comparison(
        results, component, eq_value, ylabel, title,
        path=None, label_prefix=""
    ):
    plt.figure(figsize=(8, 5))

    for value, (t, states) in results.items():
        plt.plot(t, states[:, component], label=f"{label_prefix}{value}")

    # Спільна рівновага для всіх трьох сценаріїв
    plt.axhline(
        y=eq_value, linestyle="--", color="gray",
        label="Рівновага"
    )

    plt.xlabel("Час, доби")
    plt.ylabel(ylabel)
    plt.title(title)
    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    if path:
        plt.savefig(path)

    plt.show()

def equilibrium(a, b, k, m, eps):
    y_star = (-eps + np.sqrt(eps**2 + 4*a*b/(k*m))) / 2
    x_star = m * y_star / b
    return [x_star, y_star]


def plot_parameter_comparison(results, parameter_name):
    settings = [
        (0, "ТТГ, мМО/л", "tsh"),
        (1, "Вільний Т4, пмоль/л", "t4")
    ]

    for value, (_, _, eq_case) in results.items():
        print(
            f"{parameter_name} = {value:g}: "
            f"x* = {eq_case[0]:.6f}, y* = {eq_case[1]:.6f}"
        )

    for component, ylabel, prefix in settings:
        plt.figure(figsize=(8, 5))

        for value, (t, states, eq_case) in results.items():
            line, = plt.plot(
                t, states[:, component],
                label=f"{parameter_name} = {value:g}"
            )

            plt.axhline(
                y=eq_case[component],
                color=line.get_color(),
                linestyle="--", alpha=0.6
            )

        plt.xlabel("Час, доби")
        plt.ylabel(ylabel)
        plt.title(f"Вплив {parameter_name}: {ylabel}")
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.savefig(f"{prefix}_{parameter_name}_independent.png")
        plt.show()
def equilibrium_sensitivity(base_params, relative_change=0.2):
    # Базова рівновага
    x_base, y_base = equilibrium(**base_params)

    rows = []

    for name, base_value in base_params.items():
        for delta in [-relative_change, relative_change]:

            # Кожен дослід починаємо з базового набору
            params_case = base_params.copy()

            # Зміни тільки поточний параметр
            params_case[name] = params_case[name] * (1 + delta)

            # Рівновага для зміненого набору
            x_case, y_case = equilibrium(**params_case)

            # Відносні зміни концентрацій
            rx = (x_case- x_base) / x_base
            ry = (y_case- y_base) / y_base

            # Оцінки чутливості
            sx = rx / delta
            sy = ry / delta

            rows.append({
                "Параметр": name,
                "Зміна параметра, %": 100 * delta,
                "Нове значення": params_case[name],
                "x*": x_case,
                "y*": y_case,
                "Зміна x*, %": 100 * rx,
                "Зміна y*, %": 100 * ry,
                "S_x": sx,
                "S_y": sy,
            })

    return pd.DataFrame(rows)
def settling_time(t, states, x_eq, y_eq, tolerance=0.01):
    x = states[:, 0]
    y = states[:, 1]

    # Абсолютні відносні відхилення від рівноваги
    error_x = np.abs(x - x_eq) / x_eq
    error_y = np.abs(y - y_eq) / y_eq

    # Більше відхилення в кожний момент
    error = np.maximum(error_x, error_y)

    # Індекси точок, де хоча б один гормон поза коридором
    outside = np.flatnonzero(error > tolerance)

    if outside.size == 0:
        return t[0]

    last_outside = outside[-1]

    if last_outside == len(t) - 1:
        return np.nan  # Потрібен довший проміжок спостереження

    return t[last_outside + 1]
if __name__ == "__main__":
    x_eq = 2
    y_eq = 12
    state = [x_eq, y_eq]
    initial_state = [2.2, 12]
    k = 0.1
    m = 0.1
    eps = 24.0
    b = m*y_eq/x_eq
    a = k*x_eq*(y_eq + eps)

    t_span = [0,120]

    t_eval = np.linspace(t_span[0], t_span[1], 1201)
    result = rhs(0, initial_state, a, b, k, m, eps)
    sol = solve_ivp(rhs, t_span, initial_state, args=(a, b, k, m, eps), t_eval=t_eval, method ='RK45', rtol = 1e-9, atol = 1e-11, max_step = 1)
    print(sol.success)
    print(sol.message)
    print(sol.t)
    print(sol.y[0])
    print(sol.y[1])

    # plot_tsh(sol.t, sol.y[0], x_eq)
    # plot_t4(sol.t, sol.y[1], y_eq)
    # plot_deviation(
    #     sol.t, sol.y[0], x_eq,
    #     "Відхилення ТТГ, мМО/л",
    #     "Відхилення ТТГ від рівноваги"
    # )

    # plot_deviation(
    #     sol.t, sol.y[1], y_eq,
    #     "Відхилення вільного Т4, пмоль/л",
    #     "Відхилення вільного Т4 від рівноваги"
    # )
    # plot_trajectory(
    #     initial_state,
    #     sol.y[0],
    #     sol.y[1],
    #     x_eq,
    #     y_eq
    # )
    initial_states = [
    [2.2, 12],
    [1.8, 12],
    [2, 13],
    [2, 11]
    ]
    # plot_phase_portrait(initial_states, x_eq, y_eq)
    # t_rk4, states_rk4 = rk4_solve(
    # t_span, initial_state, 1200, a, b, k, m, eps
    # )
    # print(np.allclose(t_rk4, sol.t))
    # diff_x, diff_y = compare_solutions(t_rk4, states_rk4, sol)
    # D1, D2, p = estimate_rk4_order(
    #     t_span, initial_state, 120, a, b, k, m, eps
    # )

    # print("D1:", D1)
    # print("D2:", D2)
    # print("Порядок для ТТГ:", p[0])
    # print("Порядок для Т4:", p[1])
    # Базові параметри для всіх незалежних експериментів
    a0 = 7.2
    b0 = 0.6
    k0 = 0.1
    m0 = 0.1
    eps0 = 24.0

    # 1. Продукція Т4: змінюємо лише b
    results_b = {}

    # for b_value in [0.8*b0, b0, 1.2*b0]:
    #     t_case, states_case = rk4_solve(
    #         t_span, initial_state, 1200,
    #         a0, b_value, k0, m0, eps0
    #     )

    #     eq_case = equilibrium(a0, b_value, k0, m0, eps0)
    #     results_b[b_value] = (t_case, states_case, eq_case)

    # plot_parameter_comparison(results_b, "b")

    # # 2. Надходження ТТГ: змінюємо лише a
    # results_a = {}

    # for a_value in [0.8*a0, a0, 1.2*a0]:
    #     t_case, states_case = rk4_solve(
    #         t_span, initial_state, 1200,
    #         a_value, b0, k0, m0, eps0
    #     )

    #     eq_case = equilibrium(a_value, b0, k0, m0, eps0)
    #     results_a[a_value] = (t_case, states_case, eq_case)

    # plot_parameter_comparison(results_a, "a")

    # # 3. Видалення ТТГ: змінюємо лише k, a залишається сталим
    # results_k_fixed_a = {}

    # for k_value in [0.8*k0, k0, 1.2*k0]:
    #     t_case, states_case = rk4_solve(
    #         t_span, initial_state, 1200,
    #         a0, b0, k_value, m0, eps0
    #     )

    #     eq_case = equilibrium(a0, b0, k_value, m0, eps0)
    #     results_k_fixed_a[k_value] = (t_case, states_case, eq_case)

    # plot_parameter_comparison(results_k_fixed_a, "k")

    # # 4. Видалення Т4: змінюємо лише m
    # results_m = {}

    # for m_value in [0.8*m0, m0, 1.2*m0]:
    #     t_case, states_case = rk4_solve(
    #         t_span, initial_state, 1200,
    #         a0, b0, k0, m_value, eps0
    #     )

    #     eq_case = equilibrium(a0, b0, k0, m_value, eps0)
    #     results_m[m_value] = (t_case, states_case, eq_case)

    # plot_parameter_comparison(results_m, "m")
    # порівняння k
    k_values = [0.1, 0.3, 0.5]
    results_k = {}

    for k_value in k_values:
        a_value = k_value * x_eq * (y_eq + eps)

        t_case, states_case = rk4_solve(
            t_span, initial_state, 1200,
            a_value, b, k_value, m, eps
        )

        results_k[k_value] = (t_case, states_case)

    # plot_time_series_comparison(
    #     results_k, 0, x_eq,
    #     "ТТГ, мМО/л", "Порівняння динаміки ТТГ",
    #     path="tsh_k_comparison.png"
    # )

    # plot_time_series_comparison(
    #     results_k, 1, y_eq,
    #     "Вільний Т4, пмоль/л", "Порівняння динаміки Т4",
    #     path="t4_k_comparison.png"
    # )

    # Порівняння eps: решта параметрів сталі
    results_eps = {}

    for eps_value in [12.0, 24.0, 48.0]:
        t_case, states_case = rk4_solve(
            t_span, initial_state, 1200,
            a0, b0, k0, m0, eps_value
        )

        eq_case = equilibrium(a0, b0, k0, m0, eps_value)
        results_eps[eps_value] = (t_case, states_case, eq_case)

    # plot_parameter_comparison(results_eps, "eps")
    base_params = {
        "a": 7.2,
        "b": 0.6,
        "k": 0.1,
        "m": 0.1,
        "eps": 24.0,
    }

    table = equilibrium_sensitivity(base_params)
    print(table.round(4).to_string(index=False))
    results_eps_time = []

    for eps_value in [12.0, 24.0, 48.0]:
        params_case = base_params.copy()
        params_case["eps"] = eps_value

        x_eq_case, y_eq_case = equilibrium(**params_case)

        # ТТГ на 10% вище рівноваги, Т4 на рівноважному рівні
        initial_state_case = [x_eq_case * 1.1, y_eq_case]

        t_case, states_case = rk4_solve(
            [0, 120], initial_state_case, 1200, **params_case
        )

        # Передай рівновагу саме для цього eps_value
        t_return = settling_time(t_case, states_case, x_eq_case, y_eq_case)

        results_eps_time.append({
            "eps": eps_value,
            "x*": x_eq_case,
            "y*": y_eq_case,
            "Час повернення, діб": t_return,
        })

    print(pd.DataFrame(results_eps_time).round(4).to_string(index=False))

    base_time = 28.6
    results_time = []

    for _, row in table.iterrows():
        name = row["Параметр"]

        params_case = base_params.copy()
        params_case[name] = row["Нове значення"]

        x_eq_case, y_eq_case = equilibrium(**params_case)

        # ТТГ на 10% вище рівноваги, Т4 на рівноважному рівні
        initial_state_case = [x_eq_case * 1.1, y_eq_case]

        t_case, states_case = rk4_solve(
            [0, 120], initial_state_case, 1200, **params_case
        )

        time_case = settling_time(t_case, states_case, x_eq_case, y_eq_case)

        # Від нового часу відніми базовий
        difference = time_case - base_time

        results_time.append({
            "Параметр": name,
            "Зміна параметра, %": row["Зміна параметра, %"],
            "Час повернення, діб": time_case,
            "Різниця з базою, діб": difference,
        })

    time_table = pd.DataFrame(results_time)
    print(time_table.round(1).to_string(index=False))
    results_initial = {}

    for state0 in initial_states:
        results_initial[tuple(state0)] = rk4_solve(
            t_span, state0, 1200, **base_params
        )

    plot_time_series_comparison(
        results_initial, 0, x_eq,
        "ТТГ, мМО/л", "ТТГ за різних початкових станів",
        path="tsh_initial_states.png",
        label_prefix="Початковий стан ",
    )

    plot_time_series_comparison(
        results_initial, 1, y_eq,
        "Вільний Т4, пмоль/л", "Т4 за різних початкових станів",
        path="t4_initial_states.png",
        label_prefix="Початковий стан ",
    )
    rows_initial = []

    for (x0, y0), (t_case, states_case) in results_initial.items():
        x = states_case[:, 0]
        y = states_case[:, 1]

        max_x_pct = 100 * np.max(np.abs(x - x_eq)) / x_eq
        max_y_pct = 100 * np.max(np.abs(y - y_eq)) / y_eq

        time_case = settling_time(t_case, states_case, x_eq, y_eq)

        rows_initial.append({
            "Початковий стан": f"({x0:g}; {y0:g})",
            "Макс. відхилення ТТГ, %": max_x_pct,
            "Макс. відхилення Т4, %": max_y_pct,
            "Час повернення, діб": time_case,
        })

    initial_table = pd.DataFrame(rows_initial)
    print(initial_table.round(3).to_string(index=False))