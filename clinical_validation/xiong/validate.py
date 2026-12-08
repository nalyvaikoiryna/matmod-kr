"""Прогноз ТТГ і FT4 за T1 та порівняння з аналізами T2 і T3."""

import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from main import BASE_PARAMETERS, REFERENCE_EQUILIBRIUM, rhs

FOLDER = Path(__file__).resolve().parent
FILES = ("pone.0288863.s004.xlsx", "pone.0288863.s005.xlsx")
RESULT = FOLDER / "results" / "rct_comparison_simple.xlsx"
CHART = FOLDER / "plots" / "error_over_time.png"
T3_CHART = FOLDER / "plots" / "t3_observed_vs_predicted.png"
FT4_TO_PMOL = 12.87
MINUTES_PER_DAY = 1440

# Ті самі рівняння та параметри, що й на графіках моделі.
EQUILIBRIUM = REFERENCE_EQUILIBRIUM


def model(_t, state):
    """Рівняння з курсової; state = [ТТГ, вільний Т4]."""
    return rhs(_t, state, **BASE_PARAMETERS)


def hormone_pair(row):
    """ТТГ у мМО/л і вільний Т4 у пмоль/л з рядка оригінального Excel."""
    return (float(row["TSH(uIU/ml)"]), float(row["FT4(ng/dl)"]) * FT4_TO_PMOL)


def read_book(path):
    """Читаємо три аналізи та тривалість операції за номером пацієнта."""
    book = pd.ExcelFile(path)
    op_name = next(s for s in book.sheet_names if s.lower() == "intraoperative information")
    sheets = {s: pd.read_excel(book, sheet_name=s) for s in ("T1", "T2", "T3")}
    operation = pd.read_excel(book, sheet_name=op_name)
    for table in [*sheets.values(), operation]:
        id_column = next(c for c in table if c.lower() == "case number")
        table.set_index(id_column, inplace=True)
        if table.index.hasnans or not table.index.is_unique:
            raise ValueError(f"{path.name}: некоректні номери пацієнтів")
    ids = sheets["T1"].index
    if any(set(table.index) != set(ids) for table in [*sheets.values(), operation]):
        raise ValueError(f"{path.name}: номери пацієнтів між аркушами не збігаються")
    return sheets, operation, ids


def plot_errors(comparison):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), constrained_layout=True)
    fig.suptitle("Як змінюється середня абсолютна похибка", fontsize=15)
    for ax, hormone, unit in zip(axes, ("TSH", "FT4"), ("мМО/л", "пмоль/л")):
        data = comparison[comparison.hormone == hormone]
        means = data.groupby("visit").agg(
            days=("t_days", "mean"), mae=("absolute_error", "mean")
        ).loc[["T2", "T3"]]
        bars = ax.bar([0, 1], means.mae, color=["#2563eb", "#e67e22"], width=0.55)
        ax.set_xticks([0, 1], [f"{visit}\n≈ {day:.1f} доби від T1".replace(".", ",")
                              for visit, day in zip(means.index, means.days)])
        ax.set(title="ТТГ" if hormone == "TSH" else "Вільний Т4",
               ylabel=f"Середня абсолютна похибка, {unit}")
        ax.set_ylim(0, means.mae.max() * 1.28)
        ax.bar_label(bars, labels=[f"{value:.2f}".replace(".", ",") for value in means.mae],
                     padding=5)
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    fig.savefig(CHART, dpi=160)
    plt.close(fig)


def plot_t3_comparison(comparison):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), constrained_layout=True)
    fig.suptitle("T3: фактичний аналіз і прогноз моделі", fontsize=15)
    for ax, hormone, unit in zip(axes, ("TSH", "FT4"), ("мМО/л", "пмоль/л")):
        data = comparison[(comparison.hormone == hormone) & (comparison.visit == "T3")]
        upper = max(data.observed.max(), data.predicted.max()) * 1.06
        ax.scatter(data.observed, data.predicted, color="#2563eb", alpha=0.7)
        ax.plot([0, upper], [0, upper], "--", color="#64748b", label="Ідеальний збіг")
        ax.set(xlim=(0, upper), ylim=(0, upper),
               title="ТТГ" if hormone == "TSH" else "Вільний Т4",
               xlabel=f"Фактичне значення, {unit}",
               ylabel=f"Прогноз моделі, {unit}")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.2)
        ax.legend(loc="upper left")
    fig.savefig(T3_CHART, dpi=160)
    plt.close(fig)


def main(target="all"):
    rows = []
    for filename in FILES:
        sheets, operation, ids = read_book(FOLDER / "data" / filename)
        source = Path(filename).stem.rsplit(".", 1)[-1]
        for case in ids:
            minutes = float(operation.loc[case, "Length of operation (min)"])
            if minutes <= 60:
                raise ValueError(f"{filename}, пацієнт {case}: тривалість операції <= 60 хв")
            # T1 зроблено через годину від початку операції, T2 — наприкінці.
            # T3 зроблено через три доби після T2.
            t2 = (minutes - 60) / MINUTES_PER_DAY
            t3 = t2 + 3

            initial = hormone_pair(sheets["T1"].loc[case])
            solution = solve_ivp(model, (0, t3), initial, t_eval=[t2, t3],
                                 rtol=1e-9, atol=1e-11)
            if not solution.success:
                raise RuntimeError(f"{filename}, пацієнт {case}: {solution.message}")

            for visit, day, forecast in zip(("T2", "T3"), (t2, t3), solution.y.T):
                actual = hormone_pair(sheets[visit].loc[case])
                for hormone, unit, observed, predicted, previous, equilibrium in zip(
                    ("TSH", "FT4"), ("mIU/L", "pmol/L"),
                    actual, forecast, initial, EQUILIBRIUM
                ):
                    rows.append({
                        "patient_id": f"{source}-{case}", "visit": visit,
                        "t_days": day, "hormone": hormone, "unit": unit,
                        "observed": observed, "predicted": predicted,
                        "absolute_error": abs(predicted - observed),
                        "previous": previous,
                        "previous_absolute_error": abs(previous - observed),
                        "equilibrium": equilibrium,
                        "equilibrium_absolute_error": abs(equilibrium - observed),
                    })

    comparison = pd.DataFrame(rows)
    methods = (
        ("Модель", "absolute_error"),
        ("Попередній аналіз", "previous_absolute_error"),
        (f"Рівновага ({EQUILIBRIUM[0]:g}; {EQUILIBRIUM[1]:g})",
         "equilibrium_absolute_error"),
    )
    summary_rows = []
    for (visit, hormone, unit), group in comparison.groupby(
        ["visit", "hormone", "unit"], sort=False
    ):
        observed_total = np.abs(group["observed"]).sum()
        for method, error_column in methods:
            errors = group[error_column]
            summary_rows.append({
                "visit": visit, "hormone": hormone, "unit": unit,
                "method": method, "n": len(group), "mae": errors.mean(),
                "wape_pct": 100 * errors.sum() / observed_total
                if observed_total else np.nan,
            })
    summary = pd.DataFrame(summary_rows)
    if target in ("all", "excel"):
        RESULT.parent.mkdir(exist_ok=True)
        with pd.ExcelWriter(RESULT) as writer:
            comparison.to_excel(writer, sheet_name="Comparison", index=False)
            summary.to_excel(writer, sheet_name="Summary", index=False)
    if target in ("all", "error"):
        CHART.parent.mkdir(exist_ok=True)
        plot_errors(comparison)
    if target in ("all", "t3"):
        T3_CHART.parent.mkdir(exist_ok=True)
        plot_t3_comparison(comparison)
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    paths = {"excel": RESULT, "error": CHART, "t3": T3_CHART}
    for name in (("excel", "error", "t3") if target == "all" else (target,)):
        print(f"Оновлено: {paths[name]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", nargs="?", default="all",
                        choices=("all", "excel", "error", "t3"),
                        help="all: усі файли; excel: таблиця; error: похибка; t3: факт і прогноз")
    main(parser.parse_args().target)
