# Документ о терминологии и нейминге / Terminology & Naming Document

**Проект:** CPEJIC — компенсация температурного дрейфа сопротивления обмотки при бессенсорном определении потокосцепления (weber-ampere characteristic).
**Project:** CPEJIC — compensation of winding-resistance thermal drift in sensorless flux-linkage (weber-ampere characteristic) measurement.

Статус: **ЗАМОРОЗЕНО** с момента M1. Любые изменения имен, констант и соглашений о знаках запрещены без нового milestone.
Status: **FROZEN** as of milestone M1. Any change of names, constants, or sign conventions is forbidden without a new milestone.

---

## 1. Официальное название метода / Official Method Name

**RU (официально):**

> «Причинный параметрический метод экспоненциальной компенсации температурного дрейфа сопротивления обмотки (метод экспоненциального джоулева интегратора, ЭДжИ)»

**EN (official):**

> "Causal Parametric Exponential Joule-Integral Compensation (CPEJIC)"

Короткие обозначения: **ЭДжИ** (RU), **CPEJIC** (EN).
Short designations: **ЭДжИ** (RU), **CPEJIC** (EN).

Официальные строки зафиксированы в `src/instance.py` (`METHOD_NAME_RU`, `METHOD_NAME_EN`, `METHOD_ABBR_RU`, `METHOD_ABBR_EN`) и автоматически проверяются в каждом milestone (`names_match`).
The official strings are frozen in `src/instance.py` and verified automatically in every milestone (`names_match` check).

---

## 2. Критерии и обоснование нейминга / Naming Criteria and Justification

Название построено по трем осям: **CAUSAL + PARAMETRIC + EXPONENTIAL JOULE INTEGRATOR**.
The name is built along three axes: **CAUSAL + PARAMETRIC + EXPONENTIAL JOULE INTEGRATOR**.

### 2.1 CAUSAL / Причинный

RU: Оценка `psi_hat(t)` формируется в момент времени `t` исключительно по данным, доступным до `t` (включительно). Будущие граничные события не используются; метод — рекурсивно вычисляемая онлайн-система. Контраст: ретроспективные методы замыкания контура (RRLC, Paper 2) требуют знания траектории на всем интервале и решают глобальную регуляризованную задачу задним числом.

EN: The estimate `psi_hat(t)` is produced at time `t` using only data up to `t` (inclusive). No future boundary events are used; the method is a recursively computable online system. Contrast: retrospective loop-closure methods (RRLC, Paper 2) require the trajectory over the whole interval and solve a global regularized problem a posteriori.

### 2.2 PARAMETRIC / Параметрический

RU: Метод требует априорного теплового параметра `beta = alpha*R_I/(c*m)`, задаваемого из табличных данных (nameplate/datasheet): `alpha` — температурный коэффициент сопротивления меди, `c` — удельная теплоемкость меди, `m` — масса меди обмотки, `R_I` — начальное («холодное») сопротивление. Без `beta` метод неприменим; отсюда «параметрический».

EN: The method requires the a priori thermal parameter `beta = alpha*R_I/(c*m)` taken from nameplate/datasheet data: `alpha` — temperature coefficient of copper resistivity, `c` — specific heat of copper, `m` — copper mass of the winding, `R_I` — initial (cold) resistance. Without `beta` the method is inapplicable; hence "parametric".

### 2.3 EXPONENTIAL JOULE INTEGRATOR / Экспоненциальный джоулев интегратор

RU: Точное дискретное обновление `R_k = R_{k-1} * exp(beta * i_k^2 * dt)` является точным решением линейного ОДУ `dR/dt = beta*i(t)^2*R` для кусочно-постоянного `i^2` на шаге `dt`. В замкнутом виде `R(t) = R_I * exp(beta*J(t))`, где `J(t) = ∫ i^2 dt` — джоулев интеграл. Отсюда «экспоненциальный джоулев интегратор».

EN: The exact discrete update `R_k = R_{k-1} * exp(beta * i_k^2 * dt)` is the exact solution of the linear ODE `dR/dt = beta*i(t)^2*R` for piecewise-constant `i^2` on a step `dt`. In closed form `R(t) = R_I * exp(beta*J(t))` with `J(t) = integral of i^2 dt` (the Joule integral). Hence "exponential Joule integrator".

---

## 3. Отказ от устаревшего термина «ресурсный метод» / Rejection of the Legacy Term "Resource Method"

RU: Термин «ресурсный метод» отвергается, потому что он описывает происхождение данных (data provenance), а не математическую структуру метода. Кроме того, он ложно подразумевает вычислительную тяжесть: фактическое обновление имеет сложность O(1) на отсчет.

EN: The legacy term "resource method" («ресурсный метод») is rejected because it describes data provenance, not the mathematical structure of the method. It also falsely implies computational heaviness: the actual update is O(1) per sample.

Mapping old -> new terminology (таблица соответствия):

| RU legacy | EN legacy | New name (EN) | Abbrev. | Paper |
|---|---|---|---|---|
| ресурсный метод | resource method | Causal Parametric Exponential Joule-Integral Compensation | CPEJIC (ЭДжИ) | 1 |
| оперативный / экспресс метод | operative / express method | Retrospective Regularized Loop-Closure Compensation | RRLC | 2 |
| гибридный метод (ресурсный + экспресс) | hybrid method (resource + express) | Self-Calibrating Exponential Thermal Observer | SCETO | 3 |

---

## 4. Соглашение о знаках / Sign Convention Declaration (MANDATORY)

Соглашение введено предшествующей метрологической ревизией и является обязательным для всех sub-steps.
The convention was introduced by the prior metrological audit and is mandatory for all subsequent sub-steps.

- Дрейф сопротивления определяется как: **`delta_R(t) = R(t) - R_I >= 0`** при нагреве (heating).
  Resistance drift is defined as: **`delta_R(t) = R(t) - R_I >= 0`** during heating.
- Точное уравнение ошибки магнитопотока / Exact flux-linkage error equation:

      d(psi_hat - psi)/dt = eps_u - eps_i * R(t) + i_measured * delta_R(t)

  где `eps_u` — ошибка измерения напряжения, `eps_i` — ошибка измерения тока.
  where `eps_u` is the voltage measurement error and `eps_i` the current measurement error.
- Примечание: устаревшая формула из диссертации самосогласована **ТОЛЬКО** при инвертированном соглашении `Delta_R = R_I - R(t)`. Смешение соглашений дает ошибочный знак члена `i * delta_R`.
  Note: the legacy formula from the dissertation is self-consistent **ONLY** with the inverted convention `Delta_R = R_I - R(t)`. Mixing conventions flips the sign of the `i * delta_R` term.

---

## 5. Глоссарий сокращений / Abbreviation Glossary

| Сокр. | Расшифровка RU | Expansion EN | Значение / Meaning |
|---|---|---|---|
| CPEJIC | — | Causal Parametric Exponential Joule-Integral Compensation | Метод Paper 1 (this method, Paper 1) |
| ЭДжИ | экспоненциальный джоулев интегратор | (RU short name of the same method) | RU abbreviation of CPEJIC |
| RRLC | — | Retrospective Regularized Loop-Closure Compensation | Метод Paper 2 (Paper 2 method) |
| SCETO | — | Self-Calibrating Exponential Thermal Observer | Гибридный метод Paper 3 (hybrid method, Paper 3) |
| J(t) | джоулев интеграл | Joule integral | `J(t) = ∫ i^2 dt`, [A^2*s] |
| beta (β) | тепловой параметр | thermal parameter | `beta = alpha*R_I/(c*m)`, [1/(A^2*s)] |
| Ad | адиабатическое число | adiabatic number | `Ad = t/tau_c` |
| N_R | численное число | numerical number | `N_R = beta*i_max^2*dt` (step resolvability criterion) |

Конец документа / End of document.
