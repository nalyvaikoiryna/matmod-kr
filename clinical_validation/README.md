# Перевірка моделі ТТГ–FT4

У початковій перевірці параметри взято з `main.py` без підбору за аналізами. FT4 перераховано як 1 нг/дл = 12,87 пмоль/л. Усі команди запускають із кореня репозиторію; окремі команди для кожного файлу наведено також у [RUNBOOK.md](../RUNBOOK.md).

## Xiong et al.

[Аналізи 64 дітей](https://doi.org/10.1371/journal.pone.0288863): прогноз від T1 порівняно з T2 наприкінці операції та T3 через три доби. [Excel](xiong/results/rct_comparison_simple.xlsx), [графік похибки](xiong/plots/error_over_time.png), [фактичне й прогноз у T3](xiong/plots/t3_observed_vs_predicted.png). У таблиці є також два прості прогнози для порівняння: повтор T1 та рівновага (2; 12). Запуск усього набору: `python3 clinical_validation/xiong/validate.py`; лише Excel: додай `excel`, лише один PNG: `error` або `t3`.

## MIMIC-IV Demo

[Відкрита вибірка](https://physionet.org/content/mimic-iv-demo/2.2/): 17 пар у 5 людей. За попередньою парою прогнозовано наступну: 12 порівнянь через 36–1202 доби. [Excel із графіками похибки](mimic_demo/results/mimic_demo_validation.xlsx) містить також порівняння з повтором попереднього аналізу та рівновагою (2; 12); окремі PNG: [фактичне значення і прогноз](mimic_demo/plots/observed_vs_predicted.png), [похибка ТТГ](mimic_demo/plots/tsh_error_vs_days.png), [похибка FT4](mimic_demo/plots/ft4_error_vs_days.png). Запуск усього набору: `python3 clinical_validation/mimic_demo/validate.py`; лише Excel: додай `excel`, лише один PNG: `tsh_error`, `ft4_error` або `observed`. [Вихідні пари](mimic_demo/data/pairs.csv) відтворює `python3 clinical_validation/mimic_demo/extract.py`.

## Похибки

| Набір | Гормон | Точка | MAE | WAPE |
| --- | --- | --- | ---: | ---: |
| Xiong | ТТГ | T2 | 0,656 мМО/л | 147,3% |
| Xiong | ТТГ | T3 | 1,018 мМО/л | 828,3% |
| Xiong | FT4 | T2 | 2,883 пмоль/л | 18,3% |
| Xiong | FT4 | T3 | 3,899 пмоль/л | 31,3% |
| MIMIC | ТТГ | наступний аналіз | 7,972 мМО/л | 88,3% |
| MIMIC | FT4 | наступний аналіз | 4,681 пмоль/л | 32,3% |

На перший набір могли вплинути операція й анестезія, на другий — супутні хвороби та лікування.

## Пробний підбір параметрів

Для кожного набору окремо підібрано рівноважні значення ТТГ і FT4. Перевірка на інших людях: для Xiong MAE ТТГ 0,837 → 0,640, FT4 3,391 → 3,169; для MIMIC MAE ТТГ 7,972 → 11,457, FT4 4,681 → 7,559. У Xiong підібраний FT4 досяг нижньої межі, а в MIMIC результати на інших людях погіршилися.

Xiong: [Excel](xiong/results/calibration_experiment.xlsx), [графік](xiong/plots/calibration_mae.png). MIMIC: [Excel](mimic_demo/results/calibration_experiment.xlsx), [графік](mimic_demo/plots/calibration_mae.png). Окремий запуск: `python3 clinical_validation/calibrate.py xiong` або `python3 clinical_validation/calibrate.py mimic`; без аргументу обробляються обидва набори.

На вкладці «Перебір на сітці» результат методу Пауелла порівняно з усіма вузлами сітки 101×101 у межах $x^*\in[0{,}1;30]$, $y^*\in[2;40]$ і сітки 61×61 біля найкращого вузла. Перебір використовує ту саму функцію похибки за всіма людьми; перевірка прогнозу на інших людях залишається на вкладці «Перевірка». Для Xiong найкраща точка сітки має $(x^*,y^*)\approx(0{,}543;2)$, для MIMIC — $(4{,}679;12{,}881)$; обидві близькі до розв’язків Пауелла. Це підтримує висновок, що проблема не в невдалому запуску оптимізатора, але сітка не доводить мінімум між вузлами. Карти похибки: [Xiong](xiong/plots/equilibrium_grid.png), [MIMIC](mimic_demo/plots/equilibrium_grid.png).
