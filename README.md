# Модель ТТГ і вільного Т4

Курсова робота Ірини Наливайко: [PDF](coursework.pdf) і [вихідний текст](coursework.tex).
Модель описує взаємодію ТТГ і вільного Т4 двома диференціальними рівняннями.

## Що де знаходиться

- `main.py` — чисельні експерименти з моделі та методу Рунге — Кутти.
- `clinical_validation/xiong/validate.py` — прогноз від T1 і порівняння з T2 та T3 у наборі Xiong; вхідні таблиці в `xiong/data/`.
- `clinical_validation/mimic_demo/validate.py` — прогноз наступного аналізу за попереднім у MIMIC-IV Demo; вхідні пари в `mimic_demo/data/pairs.csv`.
- `clinical_validation/calibrate.py` — окремий пробний підбір рівноваги та перевірка на інших людях. Параметри курсової цим скриптом не підібрано.
- `clinical_validation/*/results/` — таблиці Excel; `clinical_validation/*/plots/` — графіки.

Файли `report_*.png` збережено для складання PDF; поточний `main.py` їх не створює.

Опис клінічних даних, похибок і підбору: [clinical_validation/README.md](clinical_validation/README.md).

## Запуск

Потрібен Python 3.11 або новіший. З кореня репозиторію:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
MPLBACKEND=Agg python3 main.py
python3 clinical_validation/xiong/validate.py
python3 clinical_validation/mimic_demo/validate.py
python3 clinical_validation/calibrate.py
```

Перші три скрипти запускаються незалежно. `calibrate.py` довше перебирає сітку можливих рівноваг. Для складання PDF потрібен XeLaTeX: `latexmk -xelatex coursework.tex`.
