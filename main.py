import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

# Одне місце для базового досліду. Після зміни коефіцієнтів
# рівновага нижче перераховується автоматично.
BASE_PARAMETERS = {"a": 7.2, "b": 0.6, "k": 0.1, "m": 0.1, "eps": 24.0}
INITIAL_STATE = (2.2, 12.0)
INITIAL_STATES = ((2.2, 12.0), (1.8, 12.0), (2.0, 13.0), (2.0, 11.0))
K_REGIMES = (0.1, 0.3, 0.5)
EPS_VALUES = (12.0, 24.0, 48.0)
RELATIVE_CHANGE = 0.2
TIME_END = 120.0  # доби
TIME_STEP = 0.1  # доби; для базових розрахунків RK4

def rhs(t, state, a, b, k, m, eps):
    x, y = state
    return [a / (y + eps) - k * x, b * x - m * y]

def rk4_step(t, state, h, a, b, k, m, eps):
    state = np.asarray(state, dtype=float)
    params = (a, b, k, m, eps)

    def slope(time, value):
        return np.asarray(rhs(time, value, *params), dtype=float)

    K1 = slope(t, state)
    K2 = slope(t + h/2, state + h/2 * K1)
    K3 = slope(t + h/2, state + h/2 * K2)
    K4 = slope(t + h, state + h * K3)
    return state + (h/6) * (K1 + 2*K2 + 2*K3 + K4)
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

def equilibrium(a, b, k, m, eps):
    y_star = (-eps + np.sqrt(eps**2 + 4*a*b/(k*m))) / 2
    x_star = m * y_star / b
    return [x_star, y_star]


REFERENCE_EQUILIBRIUM = tuple(map(float, equilibrium(**BASE_PARAMETERS)))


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
# Числові перевірки для таблиць курсової. Рисунки запускаються через figures.py.
def trajectory(params, initial=INITIAL_STATE, end=TIME_END, step=TIME_STEP):
    """Розв'язок RK4 на заданому проміжку."""
    return rk4_solve((0, end), initial, round(end / step), **params)


def return_time(params):
    """Час входження в 1% коридор після підвищення ТТГ на 10%."""
    x_star, y_star = equilibrium(**params)
    t, values = trajectory(params, (1.1 * x_star, y_star))
    return settling_time(t, values, x_star, y_star)


def show_baseline():
    params = BASE_PARAMETERS
    print("Параметри:", params)
    print("Початковий стан:", INITIAL_STATE)
    print("Рівновага:", tuple(round(v, 6) for v in REFERENCE_EQUILIBRIUM))
    print("Початкові похідні:", tuple(round(v, 6) for v in rhs(0, INITIAL_STATE, **params)))
    t, values = trajectory(params)
    print("Час, доби | ТТГ, мМО/л | Вільний Т4, пмоль/л")
    for day in sorted(set((0, 10, 20, 40, TIME_END))):
        if day > TIME_END:
            continue
        x, y = values[np.argmin(np.abs(t - day))]
        print(f"{day:10g} | {x:11.6f} | {y:20.6f}")
    for index, name in enumerate(("ТТГ", "Т4")):
        minimum = np.argmin(values[:, index])
        maximum = np.argmax(values[:, index])
        print(f"{name}: мінімум {values[minimum, index]:.6f} на {t[minimum]:.1f} доби; "
              f"максимум {values[maximum, index]:.6f} на {t[maximum]:.1f} доби")


def show_solver_check():
    params = BASE_PARAMETERS
    t, values = trajectory(params)
    sol = solve_ivp(rhs, (0, TIME_END), INITIAL_STATE,
                    args=tuple(params[name] for name in ("a", "b", "k", "m", "eps")),
                    t_eval=t, method="RK45",
                    rtol=1e-9, atol=1e-11, max_step=1)
    if not sol.success:
        raise RuntimeError(sol.message)
    differences = np.max(np.abs(values - sol.y.T), axis=0)
    d1, d2, order = estimate_rk4_order(
        (0, TIME_END), INITIAL_STATE, round(TIME_END), **params
    )
    for name, difference, first, second, p in zip(("ТТГ", "Т4"), differences, d1, d2, order):
        print(f"{name}: RK4–RK45={difference:.9g}; D1={first:.9g}; "
              f"D2={second:.9g}; D1/D2={first/second:.4f}; p={p:.4f}")


def show_initial_states():
    x_star, y_star = REFERENCE_EQUILIBRIUM
    rows = []
    for initial in INITIAL_STATES:
        t, values = trajectory(BASE_PARAMETERS, initial)
        rows.append({
            "Початковий стан": str(initial),
            "Макс. ТТГ, %": 100 * np.max(np.abs(values[:, 0] - x_star)) / x_star,
            "Макс. Т4, %": 100 * np.max(np.abs(values[:, 1] - y_star)) / y_star,
            "Повернення, діб": settling_time(t, values, x_star, y_star),
        })
    print(pd.DataFrame(rows).round(3).to_string(index=False))


def show_k_regimes():
    x_star, y_star = REFERENCE_EQUILIBRIUM
    rows = []
    for k in K_REGIMES:
        params = BASE_PARAMETERS.copy()
        params["k"] = k
        params["a"] = k * x_star * (y_star + params["eps"])
        t, values = trajectory(params)
        maximum = np.argmax(values[:, 1])
        rows.append({"k": k, "a": params["a"], "Макс. Т4": values[maximum, 1],
                     "Час максимуму, діб": t[maximum]})
    print(pd.DataFrame(rows).round(6).to_string(index=False))


def show_epsilon():
    rows = []
    for eps in EPS_VALUES:
        params = BASE_PARAMETERS.copy()
        params["eps"] = eps
        x_star, y_star = equilibrium(**params)
        g = params["a"] * params["b"] / (y_star + eps) ** 2
        omega_sq = g - (params["k"] - params["m"]) ** 2 / 4
        rows.append({"eps": eps, "x*": x_star, "y*": y_star, "G": g,
                     "omega": np.sqrt(omega_sq) if omega_sq > 0 else np.nan,
                     "Повернення, діб": return_time(params)})
    print(pd.DataFrame(rows).round(6).to_string(index=False))


def show_sensitivity():
    base_time = return_time(BASE_PARAMETERS)
    table = equilibrium_sensitivity(BASE_PARAMETERS, RELATIVE_CHANGE)
    print("Чутливість рівноваги:")
    print(table.round(4).to_string(index=False))
    rows = []
    for _, row in table.iterrows():
        params = BASE_PARAMETERS.copy()
        params[row["Параметр"]] = row["Нове значення"]
        case_time = return_time(params)
        rows.append({"Параметр": row["Параметр"],
                     "Зміна, %": row["Зміна параметра, %"],
                     "Повернення, діб": case_time,
                     "Різниця з базою, діб": case_time - base_time})
    print(f"Базовий час повернення: {base_time:.1f} доби")
    print(pd.DataFrame(rows).round(2).to_string(index=False))


def show_step_check():
    """Найбільша різниця RK4 між кроками h та h/2 у сценаріях курсової."""
    x_star, y_star = REFERENCE_EQUILIBRIUM
    cases = []
    for k in K_REGIMES:
        params = BASE_PARAMETERS.copy()
        params["k"] = k
        params["a"] = k * x_star * (y_star + params["eps"])
        cases.append(params)
    for eps in EPS_VALUES:
        cases.append(dict(BASE_PARAMETERS, eps=eps))
    for name in ("a", "b", "k", "m"):
        for factor in (1 - RELATIVE_CHANGE, 1, 1 + RELATIVE_CHANGE):
            params = BASE_PARAMETERS.copy()
            params[name] *= factor
            cases.append(params)

    n_steps = round(TIME_END / TIME_STEP)
    largest = np.zeros(2)
    for params in cases:
        _, coarse = rk4_solve((0, TIME_END), INITIAL_STATE, n_steps, **params)
        _, fine = rk4_solve((0, TIME_END), INITIAL_STATE, 2 * n_steps, **params)
        largest = np.maximum(largest, np.max(np.abs(coarse - fine[::2]), axis=0))
    print(f"{len(cases)} наборів, кроки {TIME_STEP:g} і {TIME_STEP/2:g} доби")
    print(f"Найбільша розбіжність: ТТГ {largest[0]:.9g} мМО/л; "
          f"Т4 {largest[1]:.9g} пмоль/л")


REPORTS = {
    "baseline": ("базовий розв'язок і рівновага", show_baseline),
    "solver-check": ("зіставлення RK4/RK45 та порядок RK4", show_solver_check),
    "initial-states": ("показники для чотирьох початкових станів", show_initial_states),
    "k-regimes": ("максимуми Т4 для трьох режимів k", show_k_regimes),
    "epsilon": ("рівновага і час повернення при зміні eps", show_epsilon),
    "sensitivity": ("чутливість і час повернення при зміні параметрів", show_sensitivity),
    "step-check": ("RK4: найбільша різниця між кроками h та h/2", show_step_check),
}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Окремі числові перевірки для курсової")
    parser.add_argument("report", nargs="?", choices=[*REPORTS, "all"], default="all")
    parser.add_argument("--list", action="store_true", help="показати доступні перевірки")
    args = parser.parse_args()
    if args.list:
        for name, (description, _) in REPORTS.items():
            print(f"{name:16} {description}")
    else:
        for name in (REPORTS if args.report == "all" else (args.report,)):
            print(f"\n=== {name} ===")
            REPORTS[name][1]()
