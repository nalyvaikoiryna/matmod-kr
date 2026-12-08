"""Порівняти прогноз моделі з повторними аналізами MIMIC-IV Demo."""

import argparse
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from openpyxl import Workbook
from openpyxl.chart import Reference, ScatterChart, Series
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from main import BASE_PARAMETERS, REFERENCE_EQUILIBRIUM, rhs


FOLDER = Path(__file__).resolve().parent
DATA = FOLDER / "data" / "pairs.csv"
RESULT = FOLDER / "results" / "mimic_demo_validation.xlsx"
PLOTS = FOLDER / "plots"
FT4_FACTOR = 12.87  # нг/дл -> пмоль/л
EQUILIBRIUM = REFERENCE_EQUILIBRIUM  # ТТГ, FT4 з базової моделі
HORMONES = (("TSH", "ТТГ", "мМО/л"), ("FT4", "Вільний Т4", "пмоль/л"))


def model(_time, state):
    """Праві частини рівнянь для ТТГ і вільного Т4."""
    return rhs(_time, state, **BASE_PARAMETERS)


def read_pairs():
    """Одна строка CSV — одна проба з одночасно виміряними ТТГ і FT4."""
    pairs = pd.read_csv(DATA, dtype={
        "subject_id": str, "specimen_id": str,
        "tsh_labevent_id": str, "ft4_labevent_id": str,
    }, parse_dates=["charttime"])
    if len(pairs) != 17 or pairs.subject_id.nunique() != 5:
        raise ValueError("Очікується 17 пар аналізів п'яти людей")
    if pairs[["subject_id", "charttime", "tsh_uIU_mL", "ft4_ng_dL"]].isna().any().any():
        raise ValueError("У вхідних аналізах є пропущені значення")
    return pairs


def forecast(start, days):
    """Розв'язати модель від попередньої проби до наступної."""
    solution = solve_ivp(model, (0, days), start, t_eval=[days],
                         rtol=1e-9, atol=1e-11)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.y[:, -1]


def compare_visits(pairs):
    rows = []
    for person, visits in pairs.groupby("subject_id", sort=False):
        visits = visits.sort_values("charttime")
        for previous, current in zip(visits.iloc[:-1].itertuples(),
                                     visits.iloc[1:].itertuples()):
            days = (current.charttime - previous.charttime).total_seconds() / 86400
            if days <= 0:
                raise ValueError(f"Некоректний інтервал у людини {person}")
            start = (previous.tsh_uIU_mL, previous.ft4_ng_dL * FT4_FACTOR)
            actual = (current.tsh_uIU_mL, current.ft4_ng_dL * FT4_FACTOR)
            predicted = forecast(start, days)
            for index, (hormone, _title, unit) in enumerate(HORMONES):
                rows.append({
                    "person": person, "days": days, "hormone": hormone, "unit": unit,
                    "observed": actual[index], "predicted": predicted[index],
                    "previous": start[index], "equilibrium": EQUILIBRIUM[index],
                })
    result = pd.DataFrame(rows)
    result["model_error"] = (result.predicted - result.observed).abs()
    result["previous_error"] = (result.previous - result.observed).abs()
    result["equilibrium_error"] = (result.equilibrium - result.observed).abs()
    result = result.sort_values(["hormone", "days"], ascending=[False, True])
    if len(result) != 24 or result.days.min() < 35:
        raise ValueError("Очікується 12 повторних аналізів із проміжками від 36 діб")
    return result.reset_index(drop=True)


def summarize(comparison):
    """MAE = середня абсолютна похибка; WAPE = сума похибок / сума фактів."""
    rows = []
    for method, column in (("Модель", "model_error"),
                           ("Попередній аналіз", "previous_error"),
                           (f"Рівновага ({EQUILIBRIUM[0]:g}; {EQUILIBRIUM[1]:g})",
                            "equilibrium_error")):
        for hormone, _title, unit in HORMONES:
            data = comparison[comparison.hormone == hormone]
            errors = data[column]
            rows.append((method, hormone, unit, len(data), errors.mean(),
                         errors.sum() / data.observed.abs().sum()))
    return rows


def setup_sheet(sheet, title, last_column, widths):
    sheet.sheet_view.showGridLines = False
    sheet.column_dimensions["A"].width = 2
    sheet["B2"] = title
    sheet["B2"].font = Font(name="Helvetica Neue", size=14, bold=True,
                            color="233B50")
    sheet["B3"] = sheet.title
    sheet["B3"].font = Font(name="Helvetica Neue", size=10, italic=True,
                            color="5A6871")
    border = Border(bottom=Side(style="thin", color="C5D9E4"))
    for row in sheet.iter_rows(min_row=2, max_row=2, min_col=2,
                               max_col=last_column):
        for cell in row:
            cell.border = border
    for column, width in widths.items():
        sheet.column_dimensions[column].width = width


def table(sheet, headers, rows):
    for column, label in enumerate(headers, 2):
        cell = sheet.cell(7, column, label)
        cell.font = Font(name="Helvetica Neue", size=10, bold=True,
                         color="233B50")
        cell.fill = PatternFill("solid", fgColor="E9F1F5")
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = Border(bottom=Side(style="thin", color="336B87"))
    for row_number, values in enumerate(rows, 8):
        for column, value in enumerate(values, 2):
            cell = sheet.cell(row_number, column, value)
            cell.font = Font(name="Helvetica Neue", size=10, color="1F2937")
            cell.alignment = Alignment(
                horizontal="right" if isinstance(value, (int, float)) else "left",
                vertical="center",
            )
        sheet.row_dimensions[row_number].height = 14
    sheet.row_dimensions[7].height = 22


def add_error_chart(sheet, hormone, first_row, last_row, anchor):
    title = "ТТГ" if hormone == "TSH" else "Вільний Т4"
    chart = ScatterChart()
    chart.title = f"{title}: абсолютна похибка за часом"
    chart.x_axis.title = "Дні між аналізами"
    chart.y_axis.title = "Похибка, мМО/л" if hormone == "TSH" else "Похибка, пмоль/л"
    chart.legend = None
    chart.width = 14
    chart.height = 8
    x_values = Reference(sheet.parent["Comparison"], min_col=3,
                         min_row=first_row, max_row=last_row)
    y_values = Reference(sheet.parent["Comparison"], min_col=8,
                         min_row=first_row, max_row=last_row)
    series = Series(y_values, x_values)
    series.marker.symbol = "circle"
    series.marker.size = 6
    series.marker.graphicalProperties.solidFill = "336B87"
    series.graphicalProperties.line.noFill = True
    chart.series.append(series)
    sheet.add_chart(chart, anchor)


def write_workbook(pairs, comparison, summary):
    book = Workbook()
    overview = book.active
    overview.title = "Summary"
    detail = book.create_sheet("Comparison")
    source = book.create_sheet("Data")

    setup_sheet(overview, "MIMIC-IV Demo: модель і аналізи", 16,
                {"B": 22, "C": 16, "D": 13, "E": 13, "F": 15, "G": 13,
                 "H": 3, "I": 3, **{c: 12 for c in "JKLMNOP"}})
    overview["B5"] = "5 людей, 17 пар аналізів, 12 повторних візитів"
    overview["B15"] = "Прогноз від попереднього аналізу; параметри моделі з курсової."
    table(overview, ("Прогноз", "Гормон", "Одиниця", "Порівнянь", "MAE", "WAPE"), summary)
    for row in range(8, 14):
        overview.cell(row, 6).number_format = "0.000"
        overview.cell(row, 7).number_format = "0.0%"

    setup_sheet(detail, "Порівняння аналізів із прогнозами", 12,
                {"B": 15, "C": 17, "D": 11, "E": 13,
                 **{c: 17 for c in "FGHIJKL"}})
    detail["B5"] = "Для кожного прогнозу t = 0 — попередня спільна проба ТТГ і FT4."
    detail_rows = [
        (row.person, row.days, row.hormone, row.unit, row.observed,
         row.predicted, row.model_error, row.previous, row.previous_error,
         row.equilibrium, row.equilibrium_error)
        for row in comparison.itertuples(index=False)
    ]
    table(detail, ("ID людини", "Інтервал, діб", "Гормон", "Одиниця",
                   "Фактично", "Модель", "Абс. похибка", "Попередній",
                   "Абс. похибка", "Рівновага", "Абс. похибка"), detail_rows)
    for row in range(8, 8 + len(detail_rows)):
        detail.cell(row, 3).number_format = "0.0"
        for column in range(6, 13):
            detail.cell(row, column).number_format = "0.000"
    detail.freeze_panes = "D8"

    setup_sheet(source, "Парні аналізи MIMIC-IV Demo", 8,
                {"B": 15, "C": 16, "D": 21,
                 **{c: 18 for c in "EFGH"}})
    source["B5"] = "Джерело"
    source["C5"] = "PhysioNet MIMIC-IV Demo v2.2"
    source["C5"].hyperlink = "https://physionet.org/content/mimic-iv-demo/2.2/"
    source["C5"].style = "Hyperlink"
    source["B6"] = "Дати зсунуті; проміжки між аналізами однієї людини збережені."
    source_rows = [
        (row.subject_id, row.specimen_id, row.charttime.to_pydatetime(),
         row.tsh_uIU_mL, row.ft4_ng_dL,
         row.tsh_labevent_id, row.ft4_labevent_id)
        for row in pairs.itertuples(index=False)
    ]
    table(source, ("ID людини", "ID проби", "Зсунута дата", "ТТГ, мМО/л",
                   "FT4, нг/дл", "ID ТТГ", "ID FT4"), source_rows)
    for row in range(8, 8 + len(source_rows)):
        source.cell(row, 4).number_format = "yyyy-mm-dd hh:mm"
        for column in (5, 6):
            source.cell(row, column).number_format = "0.00"
    source.freeze_panes = "D8"

    # Comparison відсортовано за гормоном, тому кожна серія займає 12 рядків.
    add_error_chart(overview, "TSH", 8, 19, "B18")
    add_error_chart(overview, "FT4", 20, 31, "J18")
    RESULT.parent.mkdir(exist_ok=True)
    book.save(RESULT)


def plot_results(comparison, target="all"):
    PLOTS.mkdir(exist_ok=True)
    for hormone, title, unit in HORMONES:
        plot_name = "tsh_error" if hormone == "TSH" else "ft4_error"
        if target not in ("all", plot_name):
            continue
        points = comparison[comparison.hormone == hormone]
        fig, ax = plt.subplots(figsize=(7, 4.2), constrained_layout=True)
        ax.scatter(points.days, points.model_error, s=46, color="#336B87", zorder=3)
        ax.set(title=f"{title}: похибка та інтервал між аналізами",
               xlabel="Дні між аналізами", ylabel=f"Абсолютна похибка, {unit}")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color="#D8E1E8", linewidth=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        filename = "tsh_error_vs_days.png" if hormone == "TSH" else "ft4_error_vs_days.png"
        fig.savefig(PLOTS / filename, dpi=170)
        plt.close(fig)

    if target not in ("all", "observed"):
        return

    fig, axes = plt.subplots(1, 2, figsize=(10, 5), constrained_layout=True)
    fig.suptitle("MIMIC-IV Demo: фактичний аналіз і прогноз моделі", fontsize=15)
    for ax, (hormone, title, unit) in zip(axes, HORMONES):
        points = comparison[comparison.hormone == hormone]
        upper = max(points.observed.max(), points.predicted.max()) * 1.06
        ax.scatter(points.observed, points.predicted, color="#2563eb", alpha=0.7)
        ax.plot([0, upper], [0, upper], "--", color="#64748b", label="Ідеальний збіг")
        ax.set(xlim=(0, upper), ylim=(0, upper), title=title,
               xlabel=f"Фактичне значення, {unit}",
               ylabel=f"Прогноз моделі, {unit}")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.2)
        ax.legend(loc="upper left")
    fig.savefig(PLOTS / "observed_vs_predicted.png", dpi=170)
    plt.close(fig)


def main(target="all"):
    pairs = read_pairs()
    comparison = compare_visits(pairs)
    summary = summarize(comparison)
    if target in ("all", "excel"):
        write_workbook(pairs, comparison, summary)
    if target != "excel":
        plot_results(comparison, target)
    for method, hormone, _unit, _count, mae, wape in summary:
        print(f"{method:20} {hormone}: MAE {mae:.3f}, WAPE {wape:.1%}")
    paths = {"excel": RESULT,
             "tsh_error": PLOTS / "tsh_error_vs_days.png",
             "ft4_error": PLOTS / "ft4_error_vs_days.png",
             "observed": PLOTS / "observed_vs_predicted.png"}
    for name in (("excel", "tsh_error", "ft4_error", "observed")
                 if target == "all" else (target,)):
        print(f"Оновлено: {paths[name]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", nargs="?", default="all",
                        choices=("all", "excel", "tsh_error", "ft4_error", "observed"),
                        help="all: усі файли; excel: таблиця; інші: відповідний графік")
    main(parser.parse_args().target)
