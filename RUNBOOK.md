# Як швидко змінити й перезапустити дослід

Усі команди нижче виконуються **з папки `kr`**. Спочатку один раз встанови залежності:

```bash
cd /Users/macbook/matmod/kr
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

У наступних сеансах достатньо `cd /Users/macbook/matmod/kr` та `source .venv/bin/activate`. Команда `python3 figures.py --list` показує всі назви рисунків. Кожен запуск змінює лише названий PNG; `all` оновлює всі дев’ять модельних рисунків.

## Що міняти

| Прохання | Де міняти | Що перезапустити |
| --- | --- | --- |
| Інші базові `a`, `b`, `k`, `m`, `eps` | `BASE_PARAMETERS` на початку `main.py` | Потрібний рисунок через `figures.py`, потрібна числова таблиця через `main.py`, клінічні перевірки за потреби |
| Інший початковий стан для базового досліду | `INITIAL_STATE` на початку `main.py` | `time-series`, `deviation`, `k-regimes`, `eps`, `production`, `clearance` |
| Інші чотири стани для порівняння | `INITIAL_STATES` на початку `main.py` | `phase`, `initial-tsh`, `initial-ft4`; `python3 main.py initial-states` |
| Інші три значення `k` або `eps` | `K_REGIMES` або `EPS_VALUES` на початку `main.py` | `k-regimes` або `eps`; відповідно `python3 main.py k-regimes` або `python3 main.py epsilon` |
| Інший відсоток незалежної зміни параметрів | `RELATIVE_CHANGE` на початку `main.py` | `production`, `clearance`, `python3 main.py sensitivity` |
| Інший вигляд графіка | відповідна функція (`time_series()`, `phase()` тощо) у `figures.py` | команда лише для цього графіка |
| Інший проміжок часу або крок чисельного розв’язання | `TIME_END` або `TIME_STEP` на початку `main.py` | відповідний рисунок і таблиця |
| Інша формула диференціальних рівнянь | `rhs()` у `main.py` | усі дотичні досліди; також див. зауваження нижче |

`REFERENCE_EQUILIBRIUM` обчислюється з `BASE_PARAMETERS`: якщо змінити один коефіцієнт, стаціонарний стан перераховується автоматично. Якщо треба змінити `k` **зі збереженням** рівноваги `(x*, y*)`, одночасно задай `a = k·x*·(y* + eps)` та `b = m·y*/x*`. Наприклад, для `(2; 12)`, `k = 0.2`, `m = 0.1`, `eps = 24`: `a = 14.4`, `b = 0.6`. У графіку `k-regimes` потрібне `a` для кожного `k` код перераховує сам. У графіку `clearance` його навмисно **не** перераховують: це інший експеримент.

## Окремі рисунки моделі

Команда має вигляд `python3 figures.py НАЗВА`.

| НАЗВА | Що побачиш | Файл, який оновиться |
| --- | --- | --- |
| `time-series` | ТТГ і вільний Т4 за часом | `report_time_series.png` |
| `deviation` | Відхилення від рівноваги | `report_deviation_zoom.png` |
| `phase` | Фазові траєкторії | `report_phase_portrait.png` |
| `initial-tsh` | ТТГ за різних початкових станів | `tsh_initial_states.png` |
| `initial-ft4` | Вільний Т4 за різних початкових станів | `t4_initial_states.png` |
| `k-regimes` | Три режими `k` зі спільною рівновагою | `report_k_regimes.png` |
| `eps` | Зміна `eps` за сталих інших коефіцієнтів | `report_eps_effect.png` |
| `production` | Незалежна зміна `a` та `b` | `report_production_effect.png` |
| `clearance` | Незалежна зміна `k` та `m` | `report_clearance_effect.png` |

Наприклад, `python3 figures.py phase` оновить лише фазовий портрет. Для пробного рисунка в іншій папці: `python3 figures.py phase --output-dir /private/tmp/proba`; вихідний PNG у `kr` тоді залишиться незмінним. `python3 figures.py all` відновить усі дев’ять модельних PNG.

Для збільшених відхилень межі осей задано в `TSH_ZOOM` і `FT4_ZOOM` на початку `figures.py`. Якщо нові параметри виводять лінії за межі кадру, зміни ці межі.

## Числа для таблиць курсової

`python3 main.py --list` покаже доступні числові перевірки. Результат друкується у терміналі:

| Команда | Результат |
| --- | --- |
| `python3 main.py baseline` | рівновага, початкові похідні та базовий розв’язок |
| `python3 main.py solver-check` | розбіжність RK4/RK45 та перевірка порядку RK4 |
| `python3 main.py initial-states` | максимальні відхилення та час повернення для чотирьох станів |
| `python3 main.py k-regimes` | максимум Т4 і його час для кожного режиму `k` |
| `python3 main.py epsilon` | рівновага, сила зв’язку, частота та час повернення для кожного `eps` |
| `python3 main.py sensitivity` | чутливість рівноваги та час повернення при зміні кожного параметра |
| `python3 main.py step-check` | найбільша розбіжність RK4 між кроками 0,1 і 0,05 доби для сценаріїв графіків |
| `python3 main.py all` | усі перелічені числові перевірки |

Якщо час повернення виведено як `nan`, траєкторія не встигла увійти в коридор до `TIME_END`: збільш цей проміжок і повтори дослід. У `solver-check` порівняння RK4/RK45 використовує `TIME_STEP`, а оцінка порядку окремо бере кроки приблизно 1, 0,5 і 0,25 доби.

## Лабораторні дані

Кожна команда нижче самостійно читає дані, розраховує прогноз і записує **тільки вказаний результат**. Без аргументу `validate.py` створює Excel і всі графіки свого набору.

| Команда | Результат |
| --- | --- |
| `python3 clinical_validation/xiong/validate.py excel` | `clinical_validation/xiong/results/rct_comparison_simple.xlsx` |
| `python3 clinical_validation/xiong/validate.py error` | `clinical_validation/xiong/plots/error_over_time.png` |
| `python3 clinical_validation/xiong/validate.py t3` | `clinical_validation/xiong/plots/t3_observed_vs_predicted.png` |
| `python3 clinical_validation/mimic_demo/validate.py excel` | `clinical_validation/mimic_demo/results/mimic_demo_validation.xlsx` (із графіками на аркуші Excel) |
| `python3 clinical_validation/mimic_demo/validate.py tsh_error` | `clinical_validation/mimic_demo/plots/tsh_error_vs_days.png` |
| `python3 clinical_validation/mimic_demo/validate.py ft4_error` | `clinical_validation/mimic_demo/plots/ft4_error_vs_days.png` |
| `python3 clinical_validation/mimic_demo/validate.py observed` | `clinical_validation/mimic_demo/plots/observed_vs_predicted.png` |

Вхід Xiong — два `.xlsx` у `clinical_validation/xiong/data/`; MIMIC — `clinical_validation/mimic_demo/data/pairs.csv`. Множник переведення FT4 з нг/дл у пмоль/л (`12.87`) записаний окремо у двох `validate.py`; змінюй його, лише якщо змінюється правило перерахунку одиниць. Параметри обох перевірок беруться з `main.py`.

Пробний підбір рівноваги запускається окремо:

```bash
python3 clinical_validation/calibrate.py xiong
python3 clinical_validation/calibrate.py mimic
```

Кожна команда створює `calibration_experiment.xlsx`, `calibration_mae.png` та `equilibrium_grid.png` у `results/` і `plots/` відповідного набору. Команда `python3 clinical_validation/calibrate.py all` обробляє обидва набори; вона довша, бо перебирає сітку можливих рівноваг. Усі три клінічні скрипти використовують `rhs()` із `main.py`. Якщо змінюється **форма рівнянь**, треба також переробити `equilibrium()` у `main.py` і `coefficients()` у `calibrate.py`: ці формули виведені саме для теперішніх рівнянь.

## Як отримати новий PDF

Рисунки в `coursework.tex` підключені за іменами файлів і при складанні PDF підхоплюються автоматично. **Числа в таблицях і висновках `coursework.tex` записані вручну**: якщо змінені параметри, дані або модель, звір їх з виводом команд вище та виправ відповідний текст. Числа в `clinical_validation/README.md` теж описують початковий набір і після зміни параметрів їх потрібно оновити. Для складання PDF після цього:

```bash
latexmk -xelatex coursework.tex
```

Ця команда створює `coursework.pdf`. Якщо змінюється форма рівнянь, треба також переробити аналітичні формули розділу 2, а не лише перезапустити графіки.
