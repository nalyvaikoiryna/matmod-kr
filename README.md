# Модель ТТГ і вільного Т4

Курсова робота Ірини Наливайко: [PDF](coursework.pdf) і [текст LaTeX](coursework.tex).
Модель описує взаємодію ТТГ і вільного Т4 двома диференціальними рівняннями.

## Швидкий запуск

Потрібен Python 3.11 або новіший. З кореня репозиторію:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 figures.py --list
python3 figures.py compare --k 0.2
python3 main.py --list
python3 main.py sensitivity
python3 clinical_validation/xiong/validate.py t3
python3 clinical_validation/mimic_demo/validate.py observed
```

Повна інструкція «що змінити → яку команду виконати → який файл оновиться»: [RUNBOOK.md](RUNBOOK.md). Для пробних змін параметрів вистачить команд із прапорцями; [ноутбук](defense_demo.ipynb) потрібен лише для пробної зміни формул і точного числа кроків RK4. У `figures.py` кожен із дев’яти модельних рисунків запускається окремо; пробні рисунки зберігаються в `demo/`. У `main.py` зберігаються рівняння, базові параметри та окремі числові перевірки. Клінічні скрипти окремо створюють Excel і PNG для Xiong та MIMIC-IV Demo. `clinical_validation/calibrate.py xiong` або `mimic` запускає пробний підбір рівноваги для одного набору.

Опис клінічних даних і похибок: [clinical_validation/README.md](clinical_validation/README.md). Для складання PDF після оновлення рисунків і тексту потрібен XeLaTeX: `latexmk -xelatex coursework.tex`.
