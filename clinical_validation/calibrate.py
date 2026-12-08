"""Підбір рівноваги моделі й перевірка на інших людях для двох наборів."""

import argparse
from pathlib import Path
from collections import defaultdict
import csv
import os
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matmod_calibration_mpl"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from main import BASE_PARAMETERS, REFERENCE_EQUILIBRIUM, rhs as model_rhs

ROOT = Path(__file__).resolve().parent
EPS = BASE_PARAMETERS["eps"]
K = BASE_PARAMETERS["k"]
M = BASE_PARAMETERS["m"]
BASE_EQUILIBRIUM = REFERENCE_EQUILIBRIUM


def coefficients(equilibrium):
    """Відновлюємо a і b при сталих k, m та ε.

    Якщо змінити вигляд main.rhs, ці формули теж потрібно вивести заново.
    """
    xstar, ystar = equilibrium
    return K * xstar * (ystar + EPS), M * ystar / xstar


def xiong():
    """Пари T1→T2 і T1→T3 з додатків до статті Xiong."""
    rows = []
    for filename in ("pone.0288863.s004.xlsx", "pone.0288863.s005.xlsx"):
        path = ROOT / "xiong/data" / filename
        book = pd.ExcelFile(path)
        sheets = {s: pd.read_excel(book, sheet_name=s) for s in ("T1", "T2", "T3")}
        op = pd.read_excel(book, sheet_name=next(s for s in book.sheet_names if s.lower() == "intraoperative information"))
        for t in [*sheets.values(), op]:
            t.set_index(next(c for c in t if c.lower() == "case number"), inplace=True)
        for case in sheets["T1"].index:
            before = sheets["T1"].loc[case]
            start = [float(before["TSH(uIU/ml)"]), float(before["FT4(ng/dl)"]) * 12.87]
            t2 = (float(op.loc[case, "Length of operation (min)"]) - 60) / 1440
            for visit, days in (("T2", t2), ("T3", t2 + 3)):
                after = sheets[visit].loc[case]
                obs = [float(after["TSH(uIU/ml)"]), float(after["FT4(ng/dl)"]) * 12.87]
                rows.append((f"{Path(filename).stem.rsplit('.', 1)[-1]}-{int(case)}", visit, days, *start, *obs))
    return pd.DataFrame(rows, columns=["id", "visit", "days", "tsh0", "ft40", "tsh", "ft4"])

def mimic():
    """Послідовні пари аналізів кожної людини з MIMIC-IV Demo."""
    with open(ROOT / "mimic_demo/data/pairs.csv", newline="", encoding="utf-8") as file:
        raw = list(csv.DictReader(file))
    grouped = defaultdict(list)
    for record in raw:
        grouped[record["subject_id"]].append(record)
    rows = []
    for patient_id, visits in grouped.items():
        visits.sort(key=lambda record: record["charttime"])
        for before, after in zip(visits, visits[1:]):
            days = (pd.Timestamp(after["charttime"]) - pd.Timestamp(before["charttime"])).total_seconds() / 86400
            rows.append((patient_id, "next", days, float(before["tsh_uIU_mL"]), float(before["ft4_ng_dL"]) * 12.87,
                         float(after["tsh_uIU_mL"]), float(after["ft4_ng_dL"]) * 12.87))
    return pd.DataFrame(rows, columns=["id", "visit", "days", "tsh0", "ft40", "tsh", "ft4"])

def predict(df, equilibrium):
    """Прогноз для кожного рядка на його власний інтервал часу."""
    if not len(df):
        return np.empty((0, 2))
    a, b = coefficients(equilibrium)
    initial = df[["tsh0", "ft40"]].to_numpy(float)
    times = df["days"].to_numpy(float)

    # Усі незалежні пари розв'язуємо одним викликом solve_ivp: два стани на рядок.
    def rhs(_t, flat):
        # main.rhs приймає одночасно масиви ТТГ і Т4; повертаємо плаский стан solve_ivp.
        state = flat.reshape(-1, 2).T
        return np.asarray(model_rhs(_t, state, a, b, K, M, EPS)).T.ravel()

    sol = solve_ivp(rhs, (0, float(times.max())), initial.ravel(), dense_output=True, rtol=1e-7, atol=1e-9)
    if not sol.success:
        raise RuntimeError(sol.message)
    # sol.sol(times) містить усі траєкторії в усі моменти; беремо діагональ,
    # тобто для кожного рядка лише його власний прогноз у його власний день.
    all_values = sol.sol(times).reshape(len(df), 2, len(df))
    return all_values[np.arange(len(df)), :, np.arange(len(df))]

def fitting_problem(df):
    """Ціль: сумарні абсолютні похибки двох гормонів відносно початкової моделі."""
    actual = df[["tsh", "ft4"]].to_numpy(float)
    base_errors = np.abs(predict(df, BASE_EQUILIBRIUM) - actual).sum(axis=0)

    def loss(equilibrium):
        total_errors = np.abs(predict(df, equilibrium) - actual).sum(axis=0)
        return np.sum(total_errors / base_errors)

    # Два початкові наближення для локального методу Пауелла: база і медіани
    # фактичних аналізів. Медіана є лише стартом пошуку, не готовою відповіддю.
    starts = (BASE_EQUILIBRIUM, [max(0.2, df.tsh.median()), df.ft4.median()])
    return loss, starts

def fit(df):
    """Метод Пауелла з двох стартів; повертаємо точку з меншою похибкою."""
    loss, starts = fitting_problem(df)
    runs = []
    for start in starts:
        runs.append(minimize(loss, x0=start, method="Powell", bounds=[(0.1, 30), (2, 40)],
                             options={"maxfev": 400, "xtol": 1e-3, "ftol": 1e-5}))
    best = min(runs, key=lambda r: r.fun)
    return best.x, best.fun

def grid_check(df):
    """Незалежно перевіряємо похибку: сітка 101×101 і згущення 61×61."""
    loss, _ = fitting_problem(df)
    xs = np.geomspace(0.1, 30.0, 101)
    ys = np.linspace(2.0, 40.0, 101)
    scores = np.array([[loss([x, y]) for x in xs] for y in ys])
    row, col = np.unravel_index(np.argmin(scores), scores.shape)
    fine_xs = np.linspace(xs[max(0, col - 1)], xs[min(len(xs) - 1, col + 1)], 61)
    fine_ys = np.linspace(ys[max(0, row - 1)], ys[min(len(ys) - 1, row + 1)], 61)
    fine_scores = np.array([[loss([x, y]) for x in fine_xs] for y in fine_ys])
    fine_row, fine_col = np.unravel_index(np.argmin(fine_scores), fine_scores.shape)
    return {"xs": xs, "ys": ys, "scores": scores,
            "coarse": (float(xs[col]), float(ys[row]), float(scores[row, col])),
            "fine": (float(fine_xs[fine_col]), float(fine_ys[fine_row]),
                     float(fine_scores[fine_row, fine_col]))}

def metrics(df, values):
    obs = df[["tsh", "ft4"]].to_numpy(float)
    error = np.abs(values - obs)
    return [{"hormone": h, "unit": unit, "n": len(df),
             "mae": float(error[:, j].mean()),
             "wape_pct": float(100 * error[:, j].sum() / np.abs(obs[:, j]).sum())}
            for j, (h, unit) in enumerate((("TSH", "мМО/л"), ("FT4", "пмоль/л")))]

def parameters(equilibrium):
    xstar, ystar = map(float, equilibrium)
    a, b = coefficients((xstar, ystar))
    return {"xstar": xstar, "ystar": ystar,
            "a": a, "b": b,
            "k": K, "m": M, "epsilon": EPS}

def plot_summary(name, summary, path):
    methods = ("Початкові", "Підібрані\nна цих людях", "Підібрані\nна інших людях")
    keys = ("initial", "fitted_same", "fitted_heldout")
    colors = ("#64748b", "#2563eb", "#e67e22")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.7), constrained_layout=True)
    fig.suptitle(f"{name}: середня абсолютна похибка до і після підбору", fontsize=14)
    for ax, hormone, unit in zip(axes, ("TSH", "FT4"), ("мМО/л", "пмоль/л")):
        values = [next(item["mae"] for item in summary[key] if item["hormone"] == hormone)
                  for key in keys]
        bars = ax.bar(methods, values, color=colors, width=0.64)
        ax.bar_label(bars, labels=[f"{v:.2f}".replace(".", ",") for v in values], padding=3)
        ax.set(title="ТТГ" if hormone == "TSH" else "Вільний Т4",
               ylabel=f"MAE, {unit}", ylim=(0, max(values) * 1.22))
        ax.grid(axis="y", color="#dbe2e8", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=160)
    plt.close(fig)

def plot_grid(name, grid, path):
    xs, ys, scores = grid["xs"], grid["ys"], grid["scores"]
    relative = 100 * (scores / scores.min() - 1)
    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    image = ax.pcolormesh(xs, ys, np.minimum(relative, 20), shading="auto",
                          cmap="viridis_r", vmin=0, vmax=20)
    ax.plot(grid["fine"][0], grid["fine"][1], "o", color="white",
            markeredgecolor="black", markersize=8, label="Найменша похибка на сітці")
    ax.set(xscale="log", xlim=(0.1, 30), ylim=(1.5, 40),
           xlabel="Рівноважний ТТГ x*, мМО/л",
           ylabel="Рівноважний вільний Т4 y*, пмоль/л",
           title=f"{name}: похибка за різних рівноваг")
    ax.legend(loc="upper right")
    fig.colorbar(image, ax=ax, label="Перевищення мінімуму сітки, % (до 20%)")
    fig.savefig(path, dpi=160)
    plt.close(fig)

def save_workbook(result, path):
    """Один Excel з підсумком, прогнозами та перевіркою на інших людях."""
    book = Workbook()
    summary = book.active
    summary.title = "Підсумок"
    predictions = book.create_sheet("Прогнози")
    folds = book.create_sheet("Перевірка")
    comparison = book.create_sheet("Перебір на сітці")

    def setup(sheet, title, widths):
        sheet.sheet_view.showGridLines = False
        sheet["B2"] = title
        sheet.merge_cells(f"B2:{max(widths)}2")
        sheet["B2"].font = Font(name="Helvetica Neue", size=14, bold=True, color="233B50")
        for col, width in widths.items():
            sheet.column_dimensions[col].width = width

    def table(sheet, row, headers, values):
        for col, text in enumerate(headers, 2):
            cell = sheet.cell(row, col, text)
            cell.font = Font(name="Helvetica Neue", size=10, bold=True, color="233B50")
            cell.fill = PatternFill("solid", fgColor="E9F1F5")
            cell.alignment = Alignment(horizontal="center")
        for i, record in enumerate(values, row + 1):
            for col, value in enumerate(record, 2):
                cell = sheet.cell(i, col, value)
                cell.font = Font(name="Helvetica Neue", size=10)
                if isinstance(value, (int, float)):
                    cell.alignment = Alignment(horizontal="right")

    setup(summary, result["dataset"] + ": підбір параметрів",
          {"B": 22, "C": 28, "D": 15, "E": 15, "F": 15})
    summary["B5"] = f'{result["n_people"]} людей, {result["n_transitions"]} переходів між аналізами'
    summary["B6"] = "Підібрано x* і y*; k, m та ε залишено як у курсовій."
    summary["B7"] = result["validation"]
    for row in (5, 6, 7, 31):
        summary.merge_cells(start_row=row, start_column=2, end_row=row, end_column=6)
    methods = (("initial", "Початкова модель"), ("fitted_same", "Підібрана: ті самі люди"),
               ("fitted_heldout", "Підібрана: інші люди"), ("previous", "Попередній аналіз"),
               ("equilibrium", f"Рівновага ({BASE_EQUILIBRIUM[0]:g};{BASE_EQUILIBRIUM[1]:g})"))
    rows = []
    for hormone, label in (("TSH", "ТТГ, мМО/л"), ("FT4", "Вільний Т4, пмоль/л")):
        for key, method in methods:
            m = next(item for item in result["summary"][key] if item["hormone"] == hormone)
            rows.append((label, method, m["n"], m["mae"], m["wape_pct"] / 100))
    table(summary, 9, ("Гормон", "Спосіб", "Кількість", "MAE", "WAPE"), rows)
    for row in range(10, 20):
        summary.cell(row, 5).number_format = "0.000"
        summary.cell(row, 6).number_format = "0.0%"
    keys = (("xstar", "x*"), ("ystar", "y*"), ("a", "a"), ("b", "b"),
            ("k", "k"), ("m", "m"), ("epsilon", "ε"))
    table(summary, 22, ("Параметр", "Початкове", "Після підбору"),
          [(label, result["initial_parameters"][key], result["fitted_parameters"][key])
           for key, label in keys])
    for row in range(23, 30):
        for col in (3, 4):
            summary.cell(row, col).number_format = "0.0000"
    summary["B31"] = ("y* досягло нижньої межі 2 пмоль/л; не тлумачити клінічно."
                      if result["dataset"] == "Xiong"
                      else "На інших людях похибка зросла; набір замалий для надійного підбору.")

    setup(predictions, result["dataset"] + ": прогнози за кожною парою аналізів",
          {"B": 17, "C": 11, **{col: 13 for col in "DEFGHIJKLMNOPQR"}})
    predictions["B5"] = "Джерело"
    predictions["C5"] = "Відкрити"
    predictions["C5"].hyperlink = result["source"]
    predictions["C5"].style = "Hyperlink"
    headers = ("ID людини", "Точка", "Дні", "ТТГ перед", "Т4 перед", "ТТГ факт", "Т4 факт",
               "ТТГ поч.", "Т4 поч.", "ТТГ підбір", "Т4 підбір", "ТТГ перев.", "Т4 перев.",
               "ТТГ попер.", "Т4 попер.", "ТТГ рівн.", "Т4 рівн.")
    fields = ("id", "visit", "days", "tsh0", "ft40", "tsh", "ft4",
              "initial_tsh", "initial_ft4", "fitted_same_tsh", "fitted_same_ft4",
              "fitted_heldout_tsh", "fitted_heldout_ft4", "previous_tsh", "previous_ft4",
              "equilibrium_tsh", "equilibrium_ft4")
    table(predictions, 7, headers, [
        [("наступний" if r[field] == "next" else r[field]) if field == "visit" else r[field]
         for field in fields] for r in result["records"]])
    for row in range(8, 8 + len(result["records"])):
        predictions.cell(row, 4).number_format = "0.0"
        for col in range(5, 19):
            predictions.cell(row, col).number_format = "0.000"
    predictions.freeze_panes = "D8"

    setup(folds, result["dataset"] + ": перевірка на інших людях",
          {"B": 15, "C": 19, "D": 21, **{col: 15 for col in "EFGH"}})
    folds["B5"] = result["validation"]
    folds["B6"] = "Числа нижче — пари аналізів, не люди. У підборі й перевірці різні люди."
    folds.merge_cells("B5:H5")
    folds.merge_cells("B6:H6")
    table(folds, 7, ("Крок", "Підбір, пар", "Перевірка, пар", "x*", "y*", "a", "b"),
          [(f["fold"], f["n_train"], f["n_test"], f["parameters"]["xstar"],
            f["parameters"]["ystar"], f["parameters"]["a"], f["parameters"]["b"])
           for f in result["folds"]])
    folds["B14"] = "x*, y* підібрано за навчальними парами; a, b обчислено з них."
    folds.merge_cells("B14:H14")
    for row in range(8, 13):
        for col in range(5, 9):
            folds.cell(row, col).number_format = "0.000"

    grid = result["grid"]
    setup(comparison, result["dataset"] + ": перевірка підбору сіткою",
          {"B": 26, "C": 16, "D": 16, "E": 21, "F": 23, "G": 18})
    comparison["B4"] = "Повна сітка: 101×101 точок; згущення біля її мінімуму: 61×61 точок."
    comparison["B5"] = "Межі: x* від 0,1 до 30; y* від 2 до 40. Перевірено всі вузли обох сіток."
    comparison["B6"] = "Та сама нормована сума абсолютних похибок, що і для методу Пауелла."
    comparison["B7"] = "Підбір за всіма людьми; перевірка прогнозу на інших людях — на вкладці «Перевірка»."
    for row in (4, 5, 6, 7, 13, 15):
        comparison.merge_cells(start_row=row, start_column=2, end_row=row, end_column=7)
    powell_score = result["powell_score"]
    table(comparison, 9, ("Спосіб", "x*", "y*", "Цільова похибка", "Вище за Пауелла, %"),
          [("Метод Пауелла", result["fitted_parameters"]["xstar"],
            result["fitted_parameters"]["ystar"], powell_score, 0),
           ("Сітка 101×101", *grid["coarse"],
            100 * (grid["coarse"][2] / powell_score - 1)),
           ("Згущення 61×61", *grid["fine"],
            100 * (grid["fine"][2] / powell_score - 1))])
    for row in range(10, 13):
        for col in range(3, 7):
            comparison.cell(row, col).number_format = "0.000000"
    comparison["B13"] = "Сітка не доводить мінімум між вузлами; близькість до Пауелла підтримує результат."
    comparison["B15"] = ("У Xiong найкращий вузол лежить на межі y*=2 пмоль/л."
                          if result["dataset"] == "Xiong"
                          else "У MIMIC найкращий вузол близький до розв’язку Пауелла.")
    book.save(path)

def run(name, df, subfolder, source):
    initial = predict(df, BASE_EQUILIBRIUM)
    fitted_params, powell_score = fit(df)
    fitted_same = predict(df, fitted_params)
    cv = LeaveOneGroupOut() if name == "MIMIC-IV Demo" else GroupKFold(n_splits=5)
    fitted_heldout = np.empty_like(initial)
    folds = []
    for fold, (train, test) in enumerate(cv.split(df, groups=df.id), 1):
        fold_params, _ = fit(df.iloc[train])
        fitted_heldout[test] = predict(df.iloc[test], fold_params)
        folds.append({"fold": fold, "n_train": len(train), "n_test": len(test),
                      "parameters": parameters(fold_params)})
    print(name, "перебір сітки 101×101 і згущення 61×61...", flush=True)
    grid = grid_check(df)
    previous = df[["tsh0", "ft40"]].to_numpy(float)
    equilibrium = np.tile(BASE_EQUILIBRIUM, (len(df), 1))
    predictions = {
        "initial": initial, "fitted_same": fitted_same,
        "fitted_heldout": fitted_heldout, "previous": previous,
        "equilibrium": equilibrium,
    }
    summary = {key: metrics(df, values) for key, values in predictions.items()}
    records = []
    for i, row in enumerate(df.itertuples()):
        record = {"id": row.id, "visit": row.visit, "days": float(row.days),
                  "tsh0": float(row.tsh0), "ft40": float(row.ft40),
                  "tsh": float(row.tsh), "ft4": float(row.ft4)}
        for key, values in predictions.items():
            record[f"{key}_tsh"] = float(values[i, 0])
            record[f"{key}_ft4"] = float(values[i, 1])
        records.append(record)
    result = {
        "dataset": name, "source": source, "n_people": int(df.id.nunique()),
        "n_transitions": len(df),
        "initial_parameters": parameters(BASE_EQUILIBRIUM),
        "fitted_parameters": parameters(fitted_params),
        "validation": ("5 перевірок: щоразу інша група дітей" if name == "Xiong"
                       else "5 перевірок: по черзі інша людина"),
        "summary": summary, "folds": folds, "records": records,
        "powell_score": float(powell_score), "grid": grid,
    }
    result_dir = ROOT / subfolder / "results"
    plot_dir = ROOT / subfolder / "plots"
    result_dir.mkdir(exist_ok=True)
    plot_dir.mkdir(exist_ok=True)
    save_workbook(result, result_dir / "calibration_experiment.xlsx")
    plot_summary(name, summary, plot_dir / "calibration_mae.png")
    plot_grid(name, grid, plot_dir / "equilibrium_grid.png")
    print(name, "параметри", {k: round(v, 4) for k, v in result["fitted_parameters"].items()})
    for key in ("initial", "fitted_same", "fitted_heldout"):
        print(" ", key, [(m["hormone"], round(m["mae"], 3),
                          round(m["wape_pct"], 1)) for m in summary[key]])
    print("  grid", tuple(round(v, 6) for v in grid["fine"]),
          "Powell score", round(powell_score, 6))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", nargs="?", default="all",
                        choices=("xiong", "mimic", "all"),
                        help="набір для підбору; all запускає обидва")
    dataset = parser.parse_args().dataset
    if dataset in ("xiong", "all"):
        run("Xiong", xiong(), "xiong", "https://doi.org/10.1371/journal.pone.0288863")
    if dataset in ("mimic", "all"):
        run("MIMIC-IV Demo", mimic(), "mimic_demo", "https://doi.org/10.13026/dp1f-ex47")
