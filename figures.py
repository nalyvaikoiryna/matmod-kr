"""Окремо відтворити рисунки моделі або порівняти пробний запуск із базою.

Приклади: python3 figures.py --list; python3 figures.py k-regimes;
python3 figures.py time-series --k 0.2 (пробний PNG у demo/).
Базові параметри та початкові стани задаються в main.py.
"""

import argparse
import hashlib
from itertools import cycle
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matmod_figures_mpl"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from main import (
    BASE_PARAMETERS,
    EPS_VALUES,
    INITIAL_STATE,
    INITIAL_STATES,
    K_REGIMES,
    REFERENCE_EQUILIBRIUM,
    RELATIVE_CHANGE,
    TIME_END,
    TIME_STEP,
    equilibrium,
    rhs,
    rk4_solve,
)


# Переліки k, eps та величина ±20 % задаються в main.py. Для зміни k
# одночасно перераховуємо a, зберігаючи спільну рівновагу. В інших
# дослідах решта коефіцієнтів сталі, тому рівновага змінюється.
CHANGE_FACTORS = (1 - RELATIVE_CHANGE, 1.0, 1 + RELATIVE_CHANGE)
T_SPAN = (0.0, TIME_END)
N_STEPS = round(TIME_END / TIME_STEP)
TSH_ZOOM = ((20.0, 70.0), (-0.005, 0.005))
FT4_ZOOM = ((45.0, 110.0), (-0.003, 0.005))

TSH_LABEL = "ТТГ, мМО/л"
FT4_LABEL = "Вільний Т4, пмоль/л"
COLORS = ("#2166ac", "#d95f02", "#1b7837", "#762a83")
DEMO_MODE = False
BASELINE_PARAMETERS = BASE_PARAMETERS.copy()
BASELINE_INITIAL = INITIAL_STATE
BASELINE_EQUILIBRIUM = REFERENCE_EQUILIBRIUM


def number(value):
    """Короткий числовий підпис з українською десятковою комою."""
    return f"{value:g}".replace(".", ",")


def solve(params, initial=None, method="RK4"):
    """Повертає час і дві концентрації на спільній сітці."""
    if initial is None:
        initial = INITIAL_STATE
    if method == "RK45":
        time = np.linspace(*T_SPAN, N_STEPS + 1)
        result = solve_ivp(
            rhs, T_SPAN, initial,
            args=(params["a"], params["b"], params["k"], params["m"], params["eps"]),
            t_eval=time, method="RK45", rtol=1e-9, atol=1e-11, max_step=1,
        )
        if not result.success:
            raise RuntimeError(result.message)
        values = result.y.T
    else:
        time, values = rk4_solve(T_SPAN, initial, N_STEPS, **params)
    if not np.isfinite(values).all():
        raise ValueError("Розв'язок містить нескінченні або невизначені значення")
    return time, values


def finish(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def prepare_axis(ax, component, title=None):
    if title:
        ax.set_title(title)
    ax.set_ylabel(TSH_LABEL if component == 0 else FT4_LABEL)
    ax.set_xlabel("Час, доби")
    ax.set_xlim(*T_SPAN)
    ax.grid(alpha=0.3)


def time_series(path):
    time, values = solve(BASE_PARAMETERS)
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for index, (ax, color, title) in enumerate(zip(
        axes, COLORS, ("(а) ТТГ", "(б) Вільний Т4")
    )):
        ax.plot(time, values[:, index], color=color, lw=2, label="Розв’язок")
        ax.axhline(REFERENCE_EQUILIBRIUM[index], color="0.4", ls="--", label="Рівновага")
        prepare_axis(ax, index, title)
        ax.legend()
    finish(fig, path)


def deviation(path):
    time, values = solve(BASE_PARAMETERS)
    fig, axes = plt.subplots(2, 1, figsize=(10, 7))
    for index, (ax, color, title, limits) in enumerate(zip(
        axes, COLORS, ("(а) Відхилення ТТГ", "(б) Відхилення вільного Т4"),
        (TSH_ZOOM, FT4_ZOOM),
    )):
        deviations = values[:, index] - REFERENCE_EQUILIBRIUM[index]
        ax.plot(time, deviations, color=color, lw=2)
        ax.axhline(0, color="0.4", ls="--")
        ax.set_title(title)
        ax.set_xlabel("Час, доби")
        ax.set_ylabel("x − x*, мМО/л" if index == 0 else "y − y*, пмоль/л")
        if T_SPAN[1] > limits[0][0]:
            ax.set_xlim(limits[0][0], min(limits[0][1], T_SPAN[1]))
        else:
            ax.set_xlim(*T_SPAN)
        if DEMO_MODE:
            visible = deviations[(time >= ax.get_xlim()[0]) & (time <= ax.get_xlim()[1])]
            lower, upper = min(0, visible.min()), max(0, visible.max())
            padding = max((upper - lower) * 0.1, 1e-6)
            ax.set_ylim(lower - padding, upper + padding)
        else:
            ax.set_ylim(*limits[1])
        ax.grid(alpha=0.3)
    finish(fig, path)


def phase(path):
    fig, ax = plt.subplots(figsize=(9, 6))
    for initial, color in zip(INITIAL_STATES, cycle(COLORS)):
        _, values = solve(BASE_PARAMETERS, initial, method="RK45")
        label = f"Початковий стан ({number(initial[0])}; {number(initial[1])})"
        ax.plot(values[:, 0], values[:, 1], color=color, lw=2, label=label)
        ax.scatter(initial[0], initial[1], color="0.15", s=24, zorder=5)
        # Стрілка показує напрям руху вздовж траєкторії.
        before = max(1, round((len(values) - 1) * 0.05))
        after = min(len(values) - 1, max(before + 1, round((len(values) - 1) * 0.075)))
        ax.annotate("", xy=values[after, :], xytext=values[before, :],
                    arrowprops={"arrowstyle": "->", "color": color, "lw": 2})
    x_eq, y_eq = REFERENCE_EQUILIBRIUM
    ax.scatter(x_eq, y_eq, color="#bb0000", s=80, zorder=6,
               label=f"Рівновага ({number(x_eq)}; {number(y_eq)})")
    ax.set_xlabel(TSH_LABEL)
    ax.set_ylabel(FT4_LABEL)
    ax.grid(alpha=0.3)
    ax.legend()
    finish(fig, path)


def initial_states(path, component):
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for initial, color in zip(INITIAL_STATES, cycle(COLORS)):
        time, values = solve(BASE_PARAMETERS, initial)
        label = f"Початковий стан ({number(initial[0])}; {number(initial[1])})"
        ax.plot(time, values[:, component], color=color, label=label)
    ax.axhline(REFERENCE_EQUILIBRIUM[component], color="0.4", ls="--",
               label="Рівновага")
    prepare_axis(ax, component, "ТТГ за різних початкових станів" if component == 0
                 else "Т4 за різних початкових станів")
    ax.legend(fontsize=8)
    finish(fig, path)


def initial_tsh(path):
    initial_states(path, 0)


def initial_ft4(path):
    initial_states(path, 1)


def k_regimes(path):
    x_eq, y_eq = REFERENCE_EQUILIBRIUM
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for k_value, color in zip(K_REGIMES, cycle(COLORS)):
        params = dict(BASE_PARAMETERS)
        params["k"] = k_value
        params["a"] = k_value * x_eq * (y_eq + params["eps"])
        time, values = solve(params)
        for component, ax in enumerate(axes):
            ax.plot(time, values[:, component], color=color, lw=2,
                    label=f"k = {number(k_value)}")
    for component, ax in enumerate(axes):
        ax.axhline(REFERENCE_EQUILIBRIUM[component], color="0.4", ls="--",
                   label="Рівновага")
        prepare_axis(ax, component, ("(а) ТТГ", "(б) Вільний Т4")[component])
        ax.legend()
    finish(fig, path)


def eps_effect(path):
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for eps_value, color in zip(EPS_VALUES, cycle(COLORS)):
        params = dict(BASE_PARAMETERS, eps=eps_value)
        time, values = solve(params)
        eq = equilibrium(**params)
        for component, ax in enumerate(axes):
            ax.plot(time, values[:, component], color=color, lw=2,
                    label=f"ε = {number(eps_value)}")
            ax.axhline(eq[component], color=color, ls="--", alpha=0.6)
    for component, ax in enumerate(axes):
        prepare_axis(ax, component, ("(а) ТТГ", "(б) Вільний Т4")[component])
        ax.legend()
    finish(fig, path)


def independent_effect(path, parameters):
    """Два незалежні параметри: стовпці, ТТГ/Т4: рядки."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    for column, name in enumerate(parameters):
        for factor, color in zip(CHANGE_FACTORS, cycle(COLORS)):
            params = dict(BASE_PARAMETERS)
            params[name] *= factor
            time, values = solve(params)
            eq = equilibrium(**params)
            for component in (0, 1):
                ax = axes[component, column]
                ax.plot(time, values[:, component], color=color, lw=2,
                        label=f"{name} = {number(params[name])}")
                ax.axhline(eq[component], color=color, ls="--", alpha=0.6)
        for component in (0, 1):
            ax = axes[component, column]
            prepare_axis(ax, component, f"Зміна {name}: {'ТТГ' if component == 0 else 'Т4'}")
            ax.legend(fontsize=8)
    finish(fig, path)


def production(path):
    independent_effect(path, ("a", "b"))


def clearance(path):
    independent_effect(path, ("k", "m"))


def compare(path):
    """Дві криві на одних осях: початковий і змінений дослід."""
    time, baseline = solve(BASELINE_PARAMETERS, BASELINE_INITIAL)
    _, changed = solve(BASE_PARAMETERS, INITIAL_STATE)
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    fig.suptitle("Початковий і пробний варіанти моделі")
    for component, ax in enumerate(axes):
        ax.plot(time, baseline[:, component], color="#2166ac", lw=2.2,
                label="Початковий варіант")
        ax.plot(time, changed[:, component], color="#d95f02", lw=2.2,
                label="Пробний варіант")
        original = BASELINE_EQUILIBRIUM[component]
        new = REFERENCE_EQUILIBRIUM[component]
        if np.isclose(original, new, rtol=1e-10, atol=1e-10):
            ax.axhline(original, color="0.4", ls="--", lw=1.3,
                       label=f"Спільна рівновага: {number(original)}")
        else:
            ax.axhline(original, color="#2166ac", ls="--", lw=1.3,
                       label=f"Початкова рівновага: {number(original)}")
            ax.axhline(new, color="#d95f02", ls="--", lw=1.3,
                       label=f"Пробна рівновага: {number(new)}")
        prepare_axis(ax, component, ("(а) ТТГ", "(б) Вільний Т4")[component])
        ax.legend(fontsize=8, loc="best")
    finish(fig, path)

    print("Рівновага:",
          f"({number(BASELINE_EQUILIBRIUM[0])}; {number(BASELINE_EQUILIBRIUM[1])})"
          f" → ({number(REFERENCE_EQUILIBRIUM[0])}; {number(REFERENCE_EQUILIBRIUM[1])})")
    for component, title, unit in ((0, "ТТГ", "мМО/л"), (1, "Т4", "пмоль/л")):
        extremum = np.argmin if component == 0 else np.argmax
        before_point = extremum(baseline[:, component])
        after_point = extremum(changed[:, component])
        label = "мінімум" if component == 0 else "максимум"
        print(f"{title}: {label} {number(baseline[before_point, component])}"
              f" на {number(time[before_point])} добу →"
              f" {number(changed[after_point, component])}"
              f" на {number(time[after_point])} добу {unit}; "
              f"на {number(time[-1])} добу {number(baseline[-1, component])}"
              f" → {number(changed[-1, component])} {unit}")


TARGETS = {
    "time-series": ("report_time_series.png", "ТТГ і Т4 після збурення ТТГ", time_series),
    "deviation": ("report_deviation_zoom.png", "збільшені відхилення від рівноваги", deviation),
    "phase": ("report_phase_portrait.png", "фазові траєкторії чотирьох початкових станів", phase),
    "initial-tsh": ("tsh_initial_states.png", "ТТГ для чотирьох початкових станів", initial_tsh),
    "initial-ft4": ("t4_initial_states.png", "Т4 для чотирьох початкових станів", initial_ft4),
    "k-regimes": ("report_k_regimes.png", "три режими k зі спільною рівновагою", k_regimes),
    "eps": ("report_eps_effect.png", "зміна ε за решти сталих параметрів", eps_effect),
    "production": ("report_production_effect.png", "окрема зміна a та b", production),
    "clearance": ("report_clearance_effect.png", "окрема зміна k та m", clearance),
    "compare": ("demo_comparison.png", "порівняння початкового і пробного варіантів", compare),
}


def positive_list(value):
    """Розібрати, наприклад, --k-values 0.1,0.2,0.3."""
    try:
        values = tuple(float(part.strip()) for part in value.split(","))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("очікуються числа через кому") from exc
    if not values or not all(np.isfinite(v) and v > 0 for v in values):
        raise argparse.ArgumentTypeError("усі значення мають бути додатними числами")
    return values


def apply_demo_options(args, parser):
    """Змінити параметри тільки в пам'яті цього запуску."""
    global REFERENCE_EQUILIBRIUM, INITIAL_STATE, INITIAL_STATES
    global K_REGIMES, EPS_VALUES, CHANGE_FACTORS, T_SPAN, N_STEPS, DEMO_MODE

    names = ("a", "b", "k", "m", "eps")
    demo = (any(getattr(args, name) is not None for name in names)
            or any(getattr(args, name) is not None for name in
                   ("x0", "y0", "k_values", "eps_values", "change", "days", "step"))
            or args.keep_equilibrium)
    if args.keep_equilibrium and (args.a is not None or args.b is not None):
        parser.error("--keep-equilibrium сам обчислює a і b; не поєднуй його з --a/--b")
    for name in names:
        value = getattr(args, name)
        if value is not None:
            if not np.isfinite(value) or value <= 0:
                parser.error(f"--{name} має бути додатним числом")
            BASE_PARAMETERS[name] = value
    if args.keep_equilibrium:
        x_star, y_star = REFERENCE_EQUILIBRIUM
        BASE_PARAMETERS["a"] = BASE_PARAMETERS["k"] * x_star * (y_star + BASE_PARAMETERS["eps"])
        BASE_PARAMETERS["b"] = BASE_PARAMETERS["m"] * y_star / x_star
    REFERENCE_EQUILIBRIUM = tuple(map(float, equilibrium(**BASE_PARAMETERS)))

    if args.x0 is not None or args.y0 is not None:
        x0 = INITIAL_STATE[0] if args.x0 is None else args.x0
        y0 = INITIAL_STATE[1] if args.y0 is None else args.y0
        if not np.isfinite(x0) or not np.isfinite(y0) or min(x0, y0) <= 0:
            parser.error("--x0 і --y0 мають бути додатними числами")
        INITIAL_STATE = (x0, y0)
        INITIAL_STATES = (INITIAL_STATE, *INITIAL_STATES[1:])
    if args.k_values is not None:
        K_REGIMES = args.k_values
    if args.eps_values is not None:
        EPS_VALUES = args.eps_values
    if args.change is not None:
        if not np.isfinite(args.change) or not 0 <= args.change < 1:
            parser.error("--change має бути часткою від 0 до 1; наприклад, 0.2 = 20%")
        CHANGE_FACTORS = (1 - args.change, 1, 1 + args.change)
    if args.days is not None or args.step is not None:
        days = T_SPAN[1] if args.days is None else args.days
        step = TIME_STEP if args.step is None else args.step
        if not np.isfinite(days) or not np.isfinite(step) or days <= 0 or step <= 0:
            parser.error("--days і --step мають бути додатними числами")
        T_SPAN = (0.0, days)
        N_STEPS = round(days / step)
        if N_STEPS < 2:
            parser.error("для цього проміжку вибери менший --step")
    DEMO_MODE = demo
    return demo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", nargs="?", choices=[*TARGETS, "all"])
    parser.add_argument("--list", action="store_true", help="показати назви команд і файлів")
    parser.add_argument("--output-dir", type=Path,
                        help="куди зберігати PNG (типово: demo/)")
    parser.add_argument("--report", action="store_true",
                        help="оновити рисунок курсової у корені kr; тільки без пробних параметрів")
    for name in ("a", "b", "k", "m", "eps"):
        parser.add_argument(f"--{name}", type=float, help=f"пробне значення {name}")
    parser.add_argument("--x0", type=float, help="початковий ТТГ, мМО/л")
    parser.add_argument("--y0", type=float, help="початковий вільний Т4, пмоль/л")
    parser.add_argument("--k-values", type=positive_list,
                        help="значення для k-regimes через кому, наприклад 0.1,0.2,0.3")
    parser.add_argument("--eps-values", type=positive_list,
                        help="значення для eps через кому, наприклад 12,24,36")
    parser.add_argument("--change", type=float, help="частка незалежної зміни, 0.2 = ±20%%")
    parser.add_argument("--days", type=float, help="тривалість моделювання, доби")
    parser.add_argument("--step", type=float, help="приблизний крок RK4, доби")
    parser.add_argument("--keep-equilibrium", action="store_true",
                        help="зберегти базову рівновагу, обчисливши a і b після зміни k/m/eps")
    args = parser.parse_args()
    if args.list or args.name is None:
        for name, (filename, description, _) in TARGETS.items():
            print(f"{name:13} -> {filename:31} {description}")
        return
    if args.name == "k-regimes" and args.k is not None:
        parser.error("для k-regimes задавай сценарії через --k-values 0.1,0.2,0.3")
    if args.name == "eps" and args.eps is not None:
        parser.error("для eps задавай сценарії через --eps-values 12,24,36")
    if args.name == "compare":
        if any(value is not None for value in (args.k_values, args.eps_values, args.change)):
            parser.error("compare зіставляє базовий дослід: --k-values, --eps-values і --change тут не діють")
        if all(getattr(args, name) is None for name in
               ("a", "b", "k", "m", "eps", "x0", "y0")):
            parser.error("для compare зміни хоча б один параметр, наприклад --k 0.2")
    old_params = BASE_PARAMETERS.copy()
    old_initial, old_k_values, old_eps_values = INITIAL_STATE, K_REGIMES, EPS_VALUES
    old_change, old_days, old_steps = CHANGE_FACTORS[2] - 1, T_SPAN[1], N_STEPS
    demo = apply_demo_options(args, parser)
    if args.report and (demo or args.output_dir is not None):
        parser.error("--report використовуй без пробних параметрів і без --output-dir")
    root = Path(__file__).resolve().parent
    output_dir = args.output_dir or (root if args.report else root / "demo")
    output_dir.mkdir(parents=True, exist_ok=True)
    changes, tags = [], []
    for key in old_params:
        if not np.isclose(old_params[key], BASE_PARAMETERS[key]):
            changes.append(f"{key}: {number(old_params[key])} → {number(BASE_PARAMETERS[key])}")
            tags.append(f"{key}-{BASE_PARAMETERS[key]:g}")
    for key, old, new in (("x0", old_initial[0], INITIAL_STATE[0]),
                          ("y0", old_initial[1], INITIAL_STATE[1])):
        if not np.isclose(old, new):
            changes.append(f"{key}: {number(old)} → {number(new)}")
            tags.append(f"{key}-{new:g}")
    for label, old, new in (("k-values", old_k_values, K_REGIMES),
                            ("eps-values", old_eps_values, EPS_VALUES)):
        if old != new:
            changes.append(f"{label}: {old} → {new}")
            tags.append(f"{label}-{'_'.join(f'{value:g}' for value in new)}")
    if not np.isclose(old_change, CHANGE_FACTORS[2] - 1):
        changes.append(f"change: {number(old_change)} → {number(CHANGE_FACTORS[2] - 1)}")
        tags.append(f"change-{CHANGE_FACTORS[2] - 1:g}")
    if not np.isclose(old_days, T_SPAN[1]):
        changes.append(f"days: {number(old_days)} → {number(T_SPAN[1])}")
        tags.append(f"days-{T_SPAN[1]:g}")
    if old_steps != N_STEPS:
        changes.append(f"кроків RK4: {old_steps} → {N_STEPS}")
        if args.step is not None:
            tags.append(f"step-{args.step:g}")
    if changes:
        print("Змінено:", "; ".join(changes))
    suffix = "__".join(tags)
    if len(suffix) > 120:
        suffix = suffix[:100] + "__" + hashlib.sha256(suffix.encode()).hexdigest()[:8]
    # `all` відтворює дев'ять рисунків курсової; порівняння запускають окремо.
    names = [name for name in TARGETS if name != "compare"] if args.name == "all" else [args.name]
    for name in names:
        filename, _, draw = TARGETS[name]
        base = Path(filename)
        named_file = f"{base.stem}__{suffix}{base.suffix}" if suffix and not args.report else filename
        path = output_dir / named_file
        draw(path)
        verb = "Оновлено рисунок" if args.report else ("Змінено графік" if changes else "Створено графік")
        print(f"{verb} {name}: {path}")


if __name__ == "__main__":
    main()
