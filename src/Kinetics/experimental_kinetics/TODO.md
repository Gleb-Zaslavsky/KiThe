# TODO по experimental_kinetics

## Coefficient Architecture: Current Status

The original numbered coefficient plan below is superseded where it assumes a dedicated
`CurveFit` result variant. The implementation now uses one generic `ParameterSet` record
for single-experiment fits and multi-experiment methods; Arrhenius remains a derived
analysis record, not the organizing data model.

- [x] Add a typed result catalog to `TGASeries`, with stable result IDs and parent links.
- [x] Store immutable fit snapshots: experiment/source IDs, X/Y and units, conditions,
  formula, solver, training/excluded ranges, tolerance/iteration settings, diagnostics,
  and every named coefficient. No frame or runtime model is duplicated.
- [x] Persist and merge the catalog in typed series CSV v7; preserve lineage and reject
  malformed links atomically. Catalog edits participate in the document revision.
- [x] Render a generic grouped coefficient table and export flat one-row-per-coefficient CSV.
- [x] Support multiple fits/ranges from one experiment and multiple coefficients per result.
- [x] Run optional Arrhenius analysis only on explicitly typed rate coefficients with
  compatible time units and Kelvin conditions; preserve selected result lineage.
- [x] Store Combined kinetic analysis outputs (`m`, `n`, `Ea`) as one parameter set linked
  to all source experiments.
- [x] Add typed adapters for Kissinger (Ea only) and Sublimation (Ea and k0), preserving
  the actual source experiments, settings, fit range, units, and diagnostics.
- [x] Give each experiment an immutable identity distinct from its renameable display ID;
  preserve it in typed-series CSV, create a fresh identity for every raw-file import, and
  store identity plus calculation-time ID snapshots in coefficient-result source references.
- [x] Add GUI lifecycle tests that calculate, inspect the generated record, save it to the
  series, then Save/Open the typed document for Combined, Kissinger, and Sublimation.

## Ревизия коэффициентов: открытые задачи ядра

Критерии ниже уточняют границы уже реализованного каталога. Не переносить сюда изоконверсионные кривые Ea(η).

- [x] **Fit производной без удаления измерений.** В `math/fitting.rs` путь подготовки X/Y
  отклоняет первую строку с `null`, даже если это штатный край центральной разности.
  Для обучения формировать пары из одной строки выбранных X и Y по общей маске валидности;
  хранить соответствие исходным строкам. Не дублировать соседнюю производную, не обрезать
  саму колонку η/α и не вызывать `drop_nulls` на всём опыте. Не превращать NaN/inf в
  штатные пропуски. Применять границы Fit и исключённый интервал к реальным значениям X.
  При публикации fitted-Y сохранить высоту frame и позиции строк: на пропущенных строках
  оставить null, не выдавать восстановление за наблюдение. Явный Evaluate остаётся отдельным.
- [x] **Регрессии выравнивания.** Получить `deta_dt` штатным дифференцированием; при N
  исходных строках проверить N−2 пары с правильными η, коэффициенты относительно fit
  по тем же парам вручную, обе границы и длину выходной колонки. Проверить несовпадающие
  позиции null в X/Y, постороннюю колонку с null, ограничение диапазона и недостаток
  пригодных пар (содержательный отказ без изменений). Отдельно проверить убывающую α:
  ограничение возрастающего X в Fit/reconstruction не связано с null; не сортировать X
  отдельно от Y и не менять порядок исходного frame.
- [x] **P1. Снимок при Fit, не при Save.** Fit-session теперь хранит неизменяемые identity
  и display-ID источника, единицы X/Y, температурные условия, диапазоны, solver и начальное
  приближение. Обе кнопки сохранения используют этот снимок, а не текущее состояние серии.
  GUI-регрессия: после Fit исходный опыт переименовывается, его ID повторно используется
  другим опытом с другой температурой и меняется единица времени; сохранённая запись и
  typed CSV round-trip по-прежнему содержат исходную identity, ID, секунды и условия расчёта.
- [x] **P1. Целостность ссылок при merge.** При коллизии ID переназначать не только
  `parent_result_ids`, но и `ArrheniusFitRecord.parent_fit_ids`, и каждый
  `ArrheniusPoint.fit_result_id`. Проверить согласованность всех ссылок после импорта
  двух каталогов с одинаковыми result-N и повторного Save/Open; ошибочный merge атомарен.
- [x] **P1. Идентичность стадии.** У TwoExp/ThreeExp перестановка экспонент не меняет сумму.
  Сохранять в каждой точке Arrhenius родительский fit, выбранный коэффициент и компоненту;
  проверить серию с переставленными компонентами. Не считать один и тот же индекс доказательством
  одной физической стадии и не назначать стадии автоматически по величине k.
  Arrhenius records now preserve a per-fit component mapping (name, stage, source value/unit)
  and validate it against each typed parent coefficient. GUI explicitly assigns the common
  physical-stage label, permits component-name/index changes across fits, and stores the
  normalized rate alongside source values. Mapping IDs are remapped during catalog merge and
  survive typed-series CSV Save/Open; no stage is inferred from k magnitude.
- [x] **P2. Диагностика Arrhenius.** Различать две температуры (нет остаточных степеней
  свободы), постоянный ln(k) (R² не определён) и обычный fit. Хранить ln(A); отличать
  непредставимое A, в том числе округление exp к нулю, от корректного положительного A.
  Records now persist residual degrees of freedom, typed R² status, ln(A), and representable/underflow/overflow status for A; GUI and flat CSV preserve the distinction.
- [x] **P2. Воспроизводимость.** Fit records сохраняют фактически переданное backend'у
  начальное приближение (включая преобразованный guess VarPro); Combined сохраняет все
  границы, число шагов сетки и уточнения; Kissinger сохраняет фактические пары β/T_peak,
  привязанные к исходным опытам. GUI-тесты проверяют значения до и после typed CSV round-trip.
- [x] **P2. Выдача ID после импорта.** После merge каталога со свободными result-N следующий
  insert должен сразу получить свободный ID. Проверить пустой каталог назначения и разреженные ID.
  Explicit `result-N` inserts and merges now advance the catalog counter; sparse-ID regression tests cover both.

GUI-команды и сквозные проверки: [план GUI](../../gui/experimental_kinetics_gui/TODO.md#ревизия-коэффициентов-в-gui).

## Coefficient Work: Superseded Plan

The earlier DecExp-first checklist below this heading was replaced by the generic result
catalogue design. Its unchecked items are historical and must not be read as current work.
Isoconversional `Ea(alpha)` results continue through their separate existing pipeline and
are explicitly outside coefficient-catalogue scope.

- [x] Generic typed catalogue, snapshots, multi-coefficient records, Arrhenius analysis,
  grouped GUI table, flat coefficient CSV, and typed-series Save/Open persistence.
- [x] Combined, Kissinger, and Sublimation adapters; preserve only parameters actually
  calculated by each method.
- [x] Stable source identity distinct from display ID; persist identity and calculation-time
  source-label snapshot.
- [x] Complete GUI Calculate → inspect record → Save to series → typed Save/Open tests for
  Combined, Kissinger, and Sublimation.

## Уже сделано
- [x] Убран `unused_doc_comments` у макро-обвязок в `experiment_series_main.rs`
- [x] Добавлен `experiment_series_core.rs` как отдельный дом для ядра `TGASeries`
- [x] Добавлен `experiment_series_io.rs` и вынесена CSV/serialization-логика серии
- [x] Вынесен `ops`-блок в `experiment_series_ops.rs` и убраны дубли из главного фасада
- [x] Убраны старые приватные CSV-helper'ы из `experiment_series_main.rs`
- [x] Добавлен `experiment_series_analysis.rs` для smoothing, oneframeplot и stats-обёрток
- [x] Подключён `experiment_series_core.rs` как активный источник ядра `TGASeries`
- [x] Все `experiment_series*` файлы собраны в одну папку `experiment_series/`
- [x] Добавлен snapshot-based `undo_last` для `TGADataset`, `TGAExperiment`, `TGASeries` и GUI Reverse-хелперы
- [x] Добавлена человекочитаемая history-лента для чтения в GUI

## Проверить и закончить перенос
- [x] Сверить публичную поверхность API после выноса модулей
- [x] Прогнать `cargo check` после переноса и убедиться, что сигнатуры не сломались
- [x] Довести `analysis`-модуль до рабочей финальной формы без видимых дублей

## Наблюдения
- Большой `experiment_series_main.rs` пока остаётся фасадом и точкой сборки, но его внутренняя логика уже распадается на более узкие модули.
- Для новых модулей полезно держать короткий `//!`-док сверху и смысловые разделители внутри, как в старом файле.
- Оставшиеся предупреждения `cargo check` сейчас в основном живут в других частях репозитория и не связаны с текущим переносом `experiment_series*`.


# Experimental kinetics: TODO и технический долг

Этот файл фиксирует найденные проблемы и направления развития модулей
`experimental_kinetics` и `experimental_kinetics_gui`.

Обозначения приоритета:

- **P0** — риск неправильного научного результата или повреждения данных.
- **P1** — нарушение доменных инвариантов, нестабильный API или существенный риск ошибок.
- **P2** — архитектурный долг, сложность сопровождения и неполное тестирование.
- **P3** — чистка, документация и улучшение качества кода.

## P0: корректность данных и вычислений

- [x] Учтена единица времени при вычислении производных в `derive_rate` и `derive_rate0`.
      Теперь результат маркируется в соответствии с единицей временной колонки, а не всегда как `/s`.
- [x] Проверен порядок и единицы в `apply_golden_pipeline`: pipeline переводит секунды в часы
      до вычисления `dT/dt`, `dalpha/dt` и `deta/dt`, а производные получают метаданные
      в соответствии с часовой шкалой времени (`K/h`, `/h`).
- [x] Сохранить выравнивание строк в `TGADataset::materialize`: grid и все запрошенные
      колонки фильтруются одной общей complete-case маской. Строки с `null` пропускаются
      совместно, включая штатные краевые `null` производных; независимые
      `into_no_null_iter()` не используются для сборки числового блока.
- [x] Проверять конечность материализуемых значений и строгую монотонность активной
      временной сетки после пропуска строк с `null`. Глобальный запрет на штатные `null`
      не вводить.
- [x] Проверяются физически допустимые единицы при `bind_time`, `bind_temperature` и `bind_mass`;
      GUI показывает только контекстные варианты, а бэкенд отвергает неподходящие `Unit`.
- [x] Проверять направление и конечность conversion перед интерполяцией.
      Расчётная сетка ограничена `[0, 1]`; измеренные значения могут слегка выходить
      за эти границы из-за шума и не обрезаются молча. Внутренние повторы отклоняются,
      терминальное плато полного превращения допускается.
- [x] Проверена семантика `alpha` и `eta` во всём API и закреплён единый контракт:
      `alpha` = relative mass `m/m0`, `eta` = conversion `1 - alpha`,
      а типы, комментарии и подписи приведены к этой схеме там, где берётся
      производная conversion или dimensionless mass.
- [x] Проверена природа результата `derive_dimensionless_rate`: для `alpha` и `eta`
      размерность одинаковая, а различие остаётся только в доменной семантике
      и знаке производной.
- [x] Проверены граничные значения центральной разности: для производной крайние точки
      естественно теряются, поэтому `null` на первой и последней строках и последующее
      срезание краёв через `trim_null_edges` считаются нормальным поведением.

## P1: доменная модель одного эксперимента

- [x] Закрепить различие активной схемы и повторяемой классификации Nature: поля `TGASchema`
      выбирают активную колонку роли, а `ColumnMeta::nature` может встречаться у нескольких
      колонок. Повторный binding и импорт проверяются тестами.
- [x] В `bind_time`, `bind_temperature` и `bind_mass` обновлять не только unit и binding,
      но и `ColumnMeta::nature`.
- [x] Проверять в `bind_column` и специализированных binding-методах наличие колонки
      и в `LazyFrame`, и в schema metadata до snapshot/history-изменений.
- [x] В `TGASchema::update_schema` и `drop_schema_record` обрабатывать также `E` и `R2`;
      `rename_column`/`drop_column` используют эти helpers, чтобы не оставлять устаревшие bindings.
- [x] Убрать небезопасные предположения `TGASchema::from_columns` о наличии минимум трёх
      колонок и совпадении длины `names`/`units`; неполные bindings теперь остаются `None`,
      а несовпадение метаданных и повторяющиеся имена возвращают ошибку.
- [x] Развести `Unit::Unknown` и `Unit::Dimensionless` в CSV-представлении:
      сейчас оба сериализуются как `-`, а обратно читаются как `Dimensionless`.
- [x] Расширить систему единиц или ввести размерности: минуты, K/min, mg/min и производные
      сейчас невозможно выразить без неоднозначности.
- [x] Добавить валидацию уникальности имени при создании/переименовании колонки.
      Проверка учитывает и метаданные, и фактическую схему LazyFrame; выходные колонки
      не перезаписывают существующие, а переименование в занятое имя отклоняется.
- [x] Определить политику перезаписи существующей колонки для `with_column_expr`,
      `add_column_from_vec`, фильтров и производных: новые результаты отклоняют коллизию;
      изменение существующих данных выполняется только явными in-place операциями.
- [x] Все операции, изменяющие frame или schema, пишут согласованную запись в History.
      Проверены `bind_column`, `drop_nulls` и операции импорта; лог истории уже читается в GUI.
- [x] Определена практическая семантика `OperationRecord::reversible`:
      `Expr` сам по себе не хранит снапшот, а откат реализован отдельной undo-машиной.
- [ ] Заменить потребляющий API с постоянным клонированием `TGADataset` там, где безопаснее
      и дешевле использовать контролируемую мутацию или транзакционное преобразование.
      [x] `bind_time`, `bind_temperature`, `bind_mass` и `bind_column` в `TGASeries` теперь
      мутируют выбранный эксперимент напрямую: эти операции проверяют параметры до записи,
      не меняют ID и сохраняют штатные History/undo snapshots. Тем же путём идут
      `sort_experiment_by_time` (валидация завершена до первого изменения) и `drop_nulls`
      (infallible lazy-операция), а также infallible lazy-операции `filter_rows`,
      `filter_by_mask`, `cut_interval`, `trim_range`, `scale_*` и `offset_*`. Их
      standalone consuming wrappers сохранены и делегируют тем же in-place helper-ам.
      [x] Undo snapshots хранятся в ограниченном shared copy-on-write стеке: clone dataset
      больше не копирует до 20 старых snapshots вместе с их schema; запись/удаление в клоне
      отделяет только deque handles и не затрагивает исходный стек.
      [ ] Остальные candidate-клоны в общих `mutate_by_id`/`try_mutate_by_id` и consuming
      transforms оставлены ради атомарного rollback произвольных closures. Хотя копирование
      undo-stack уже дешёвое, остаётся clone History/schema. Оптимизировать их после отдельного
      проектирования ограниченного transaction API и замеров; не убирать rollback при ошибке.
- [ ] Возвращать детерминированный порядок колонок вместо порядка ключей `HashMap`.
- [ ] Удалить `println!` из библиотечного кода; использовать `log` и настраиваемые уровни.

## P1: серия экспериментов и сериализация

- [x] Запретить или явно обработать повторяющиеся `ExperimentMeta::id`.
      Теперь `push` и `set_experiment_id` отклоняют дубликаты, а пересборка индекса больше не молчит.
- [x] Сделать `drop_experiment(index)` возвращающим `Result`, чтобы неверный индекс не вызывал panic.
- [x] Заменить `TGADomainError::NotImplemented` в `drop_experiment_by_id` на содержательную ошибку.
- [x] Reviewed cloning in `transform_by_id`/`try_transform_by_id`; retain the candidate
      clone because it guarantees rollback when a multi-step closure fails or an ID
      update collides. The rationale is documented at the API. Revisit only with a
      transaction mechanism that preserves this atomicity and evidence that cloning
      is a measurable bottleneck.
- [x] Encapsulate `experiments` and `exp_map`; both fields are private and public
      access is read-only, so external code cannot desynchronize the series index.
- [x] При series CSV roundtrip сохранять и восстанавливать `ColumnNature` и `ColumnOrigin`;
      старые `COL`-строки без Nature продолжают читаться, активные bindings получают Nature
      из схемы. Проверено roundtrip-тестом.
- [x] Preserve the `R2` binding in series CSV roundtrips; regression coverage verifies
      the binding and its `ColumnNature` after restore.
- [x] Validate `#META` format versions 1 and 2 and reject malformed, duplicate, or
      unsupported versions. Roundtrip tests cover legacy v1 metadata, escaped IDs and
      comments (tabs, line breaks, carriage returns, backslashes), and empty series.
- [x] Single-dataset CSV roundtrip сохраняет bindings, `ColumnNature` и `ColumnOrigin`;
      файлы старого формата без строки метаданных колонок читаются с прежним fallback.
- [x] Parse the CSV payload in memory with a buffered cursor; `from_csv_series` no
      longer creates an intermediate temporary file.
- [x] Зафиксировать контракт вертикального объединения: разное число строк в опытах
      допустимо; для запрошенных ролей берётся активная колонка каждого опыта, но
      единицы должны совпадать. Значения автоматически не пересчитываются; несовпадение
      возвращается как `IncompatibleUnits`. Добавлены тесты на разные длины и единицы.

## P1: численные и кинетические методы

- [ ] Централизовать проверку требований метода: число опытов, режим эксперимента,
      heating rate/isothermal temperature, обязательные природы колонок и единицы.
- [x] Проверять одинаковую длину всех предоставленных векторов `ExperimentData` до
      кинетических расчётов; несовпадение возвращает типизированную ошибку с id опыта,
      именем колонки и ожидаемой/фактической длиной.
- [x] Проверять сортировку и уникальность conversion перед линейной/сплайн-интерполяцией.
- [x] Защитить `compute_dt_matrix` от сеток длины меньше двух и неположительных `dt`.
- [x] Проверять `segments >= 2`, конечность и корректность ручного диапазона в
      `ConversionGridBuilder`.
- [x] Защитить расчёты `1/T`, `ln(rate)` и другие преобразования от нулей,
      отрицательных значений, NaN и бесконечностей.
- [ ] Унифицировать представление результатов методов (`Ea`, предэкспонента, `R2`,
      доверительные интервалы, диагностические данные).
- [ ] Добавить оценку неопределённости и устойчивости результатов к выбору диапазона conversion,
      сглаживанию и числу точек сетки.
- [ ] Добавить эталонные тесты на опубликованных или аналитически воспроизводимых наборах
      для Friedman, KAS, OFW, Starink, Vyazovkin, Kissinger, Criado и combined analysis.
- [ ] Отделить экспериментальные/альтернативные реализации (`kinetic_methods2`,
      `Criado2`, `experiment_series2/3`) от стабильного публичного API или переименовать их.

## P2: preprocessing и RustedSciThe

- [x] Зафиксировать границу ответственности пакетов: KiThe валидирует доменные входы,
      единицы, схему и pipeline; RustedSciThe предоставляет численные примитивы. Изменения
      backend рассматриваются как совместная разработка, а не как риск рассинхронизации версий.
- [x] Оборачивать ошибки Savitzky-Golay, LOWESS и сплайнов RustedSciThe в содержательные
      `TGADomainError` с операцией и колонкой; сохранять текст backend-ошибки в цепочке source.
- [x] Валидировать параметры фильтров до backend-вызова: ограничения SG окна/порядка,
      число точек/узлов, LOWESS `frac`/config и минимальную длину данных.
- [x] Явно определить и regression-тестами закрепить поведение краёв и `null`:
      rolling mean сохраняет строки и выдаёт null для неполного окна; Hampel, SG,
      LOWESS и сплайны принимают null как границу независимых участков. SG использует
      nearest-value padding внутри каждого участка; Hampel сохраняет края и пропуски,
      а стратегия Drop удаляет только обнаруженные строки. NaN/Inf отклоняются как
      некорректные значения, а не трактуются как штатные пропуски.
- [x] Зафиксировать contract resampling: выбранные ряды оцениваются на общей сетке;
      frame сохраняет исходную высоту и дополняет resampled ряды хвостовыми null;
      единицы и природа переносятся, origin становится `NumericDerived`, активные bindings
      следуют за выходными колонками. Явный `x_new` теперь действительно используется.
- [x] Проверить `*_as`/без `*_as`: одиночные convenience-варианты делегируют в общий путь;
      дополнительный общий helper не нужен и не уменьшил бы дублирование.
- [x] Добавить KiThe ↔ RustedSciThe integration regression tests для параметров и ошибок,
      выходной длины/сетки, null и обработки краёв. Это защита совместно разрабатываемого
      поведения, а не тест соответствия версий.
- [ ] Решить судьбу локального `LSQSplines2.rs`: удалить, подключить или явно пометить
      как архивную/экспериментальную реализацию.

## Совместимость фильтров и сеток

Цель: любой фильтр или сглаживатель может принять результат любого другого, в том числе
свой собственный, если выполнены математические предпосылки. Тип предыдущей операции
не является условием допуска. Предыдущие замечания о запрете `null` описывали старое
поведение и заменены текущим контрактом ниже. План GUI: [Math и цепочки обработки](../../gui/experimental_kinetics_gui/TODO.md#math-и-цепочки-обработки).

- [x] Завершить инвентаризацию всех входов в preprocessing: rolling mean, Hampel (включая
  preview/Drop), SG (включая производную), LOWESS, обычные и LSQ-сплайны, EWM и прочие
  действующие варианты. Для каждого указать входные оси, требования к сетке и размеру
  участка, поведение границ и пропусков, выходную сетку и влияние на строки. Проверить
  прямой API, пакетные обёртки, GUI и Golden Pipeline: контракт не должен зависеть от точки входа.
  Итог контракта: rolling mean — trailing row-window, неполное окно и любое null в окне дают
  null; Hampel и SG работают по строковым окнам отдельно внутри валидных участков, сохраняют
  края/разрывы, короткие участки не склеиваются; LOWESS требует конечный строго возрастающий X
  внутри каждого участка (legacy-вариант берёт bound time, а при его отсутствии row index);
  spline/LSQ принимают явный X, обучаются отдельно на участках, выдают общую сетку и null вне
  поддержки сигнала. Hampel Drop меняет строки всего frame и запрещён на смешанной resampled
  сетке или при null в bound time. EWM закомментирован и не является доступной операцией.
  Эти контракты закреплены доменной матрицей переходов, Golden Pipeline-регрессиями и GUI-тестами.
- [x] Общая подготовка входов для segmented LOWESS и spline/resampling: использовать только
  выбранные X/Y, строить общую complete-case маску и сохранять исходные индексы участков.
  Для multi-Y расчёта валидность определяется пересечением X и всех выбранных Y; посторонние
  колонки не влияют на результат, независимое уплотнение векторов не используется.
- [x] Проверить выравнивание входов во всех preprocessing-путях. Row-window фильтры
  сохраняют исходные индексы; LOWESS/spline используют совместные X/Y-маски; multi-Y
  операции применяют общую маску пересечения выбранных сигналов. Посторонние колонки не
  влияют на пригодность выбранных входов, независимое уплотнение X/Y запрещено тестами.
- [x] Зафиксировать диагностику отсутствующих и нечисловых данных: provenance различает
  края, внутренние разрывы, padding resampling и определённые строки; null задают границы
  сегментов, NaN/Inf отклоняются typed-ошибкой, `ReplaceWithNaN` создаёт null. Hampel Drop
  использует тот же preflight, что и фактическое удаление. Перерыв записи без строк в frame
  невозможно диагностировать как пропуск по одному dataset; это ограничение явно оставлено.
  Golden Pipeline trim ориентируется на свои выходы, не на посторонние null-bearing колонки.
- [x] Операции на прежней сетке возвращают результат на исходных позициях. Rolling mean
  сохраняет полное trailing-окно; SG, Hampel и LOWESS обрабатывают пригодные участки
  независимо и не используют соседей через разрыв. Hampel Drop и read-only preflight
  используют одинаковую сегментацию и маску удаления. Недостающие значения остаются null.
- [x] Добавить атомарный synchronized rolling mean для нескольких сигналов: одно окно и
  complete-case маска по X и всем выбранным колонкам дают совпадающие позиции результатов.
  X остаётся исходной по умолчанию; опциональная усреднённая X записывается отдельной колонкой
  и становится active time binding. Исходные колонки сохраняются, provenance фиксирует все
  входные зависимости, History/undo записываются одной операцией. Проверены разноместные null,
  конфликт имён, слишком короткие общие сегменты и восстановление всего состояния одним undo.
- [x] Обычные и LSQ-сплайны обучаются только на пригодных непрерывных участках и используют
  общую выходную X-сетку для выбранных сигналов. Внутри разрыва или вне поддержки сегментов
  выходные X/Y остаются null; исходные колонки сохраняются. Продолжение spline → SG покрыто тестом.
- [x] Проверки длины окна и пригодности участков выполняются до фильтрации; LOWESS и SG
  возвращают ошибку, если ни один сегмент не подходит. Обычный spline требует минимум две
  точки в сегменте, LSQ проверяет степень и число внутренних узлов для каждого сегмента;
  если ни один сегмент не пригоден, ошибка возникает до публикации колонок и undo snapshot.
- [x] Проверять конечность и строгое возрастание X для LOWESS отдельно в каждом валидном
  участке до backend-вызова; регрессии покрывают дубликаты/нарушенный порядок и null-разрывы.
- [x] Если ни один непустой сегмент Hampel не достигает длины окна, возвращать typed error до
  snapshot и записи результата. Короткие сегменты рядом с пригодными остаются без изменений
  и отражаются в warn-логе.
- [x] Защитить `trim_null_edges` и `trim_null_edges_for_columns` от непересекающихся валидных
  диапазонов: отказ происходит до History/undo/frame mutation. Целевой trim срезает строки
  frame целиком, поэтому History отмечает `AffectedColumns::All`.
- [x] В Golden Pipeline выбирать края только по его resampled time/signal-колонкам; null
  вспомогательных и ранее созданных веток не определяют число сохраняемых строк.
- [ ] Продолжить отдельную транзакционность-регрессию для всех preprocessing API. В этой
  итерации проверен GUI-отказ rolling при окне больше frame: frame, schema bindings,
  History и графики остаются неизменными, ошибка видна пользователю. Это не заменяет
  аналогичные проверки каждого прямого API и составного Golden Pipeline.
- [x] Передавать сведения о покрытии в provenance преобразования: число исходных и
  определённых строк, пропуски на краях и внутри, удалённые строки. Отчёт показывается
  в Processing и Quality Column Manager. Метрики считаются по согласованным парам;
  first/second differences строятся отдельно внутри непрерывных участков, без перехода
  через null-разрыв. Для плотного ряда остаётся один сегмент и не выполняется повторный
  collect/materialize всего frame ради этой диагностики.
- [x] Доменная матрица переходов «метод → метод»: 6×6 комбинаций Rolling, Hampel Replace,
  SG, LOWESS, spline и LSQ spline, для mass и temperature. Включены повторное применение,
  переходы в обе стороны между исходной и resampled сетками, внутренние разрывы с разными
  масками сигналов. Вместе с alignment/null/coverage проверками матрица сравнивает выход
  каждого перехода с аналитической TGA-подобной sigmoid/ramp-кривой на фактической X-сетке:
  signed bias не более 5% диапазона сигнала, NRMSE не более 8%, максимальная ошибка точки не
  более 15% размаха, correlation не ниже 0.995, размах 85–115% эталонного. В конце теста
  печатаются худшие метрики матрицы; отдельная регрессия доказывает, что постоянный вертикальный
  сдвиг не проходит, даже при corr=1.
- [x] **P1: не применять Hampel Drop к данным на смешанных сетках.** После resampling
  строки frame могут представлять разные X для исходных и производных колонок; удаление
  строки по маске одной Y удаляет несвязанное измерение остальных колонок. Запретить Drop
  при обнаружении resampling provenance или null в активной X; предложить ReplaceWithMedian,
  ReplaceWithNaN либо отдельный эксперимент на одной сетке. Проверить aligned и resampled
  случаи. Регрессии подтверждают отказ до изменения frame/History/undo; обычный aligned Drop
  сохраняет прежнее поведение.
- [x] **P1: формировать выходной список Golden Pipeline явно.** Разность списка колонок до/после
  не определяет результат при перезаписи, а trim сейчас может включать входные сигналы вместо
  spline-выходов. Trim и Save as New используют реальные имена LSQ-выходов и производных на
  общей сетке. Регрессии с leading null исходной температуры проверяют, что сетка не режется
  по исходной колонке, а в новый опыт не попадают исходные `alpha`/`eta` и температура.
- [x] **P2: интерактивные графики не соединяют точки через null-разрыв.** Доменная выборка
  хранит начала непрерывных сегментов, сохраняя совместное соответствие X/Y; renderer рисует
  каждый сегмент отдельно, а hit-testing не считает отсутствующий промежуток частью линии.
  Проверены разрыв внутри ряда, несколько сегментов и сохранение сегментации при downsampling.
- [ ] **P2: завершить аудит остальных потребителей nullable-колонок.** `get_*` и выбранные оси
  отклоняют null через строгий materialize-контракт вместо сжатия вектора; статистика сообщает
  число использованных/пропущенных значений, а производная статистика не соединяет участки
  через gap. Отдельно проверить длинный и короткий пути Plot Editor: X/Y должны сохранять
  row alignment и одинаковые разрывы. Не подменять это общим запретом null или независимым
  компактированием колонок.
- [ ] **P2: единый контракт проверки сеток для Column Manager Compare.** Одинаковая единица
  не подтверждает одинаковый X; сравнивать только согласованные пары или явно ресемплировать
  на выбранную сетку. Ручной Compare и provenance должны пользоваться одним segmented quality
  расчётом и не считать разности через gaps.
- [ ] **P2: уточнить семантику coverage.** Развести доступные строки общей маски, реально
  обработанные алгоритмом samples, определённые точки новой сетки и padding frame. Для
  multi-Y учитывать пересечение X и всех выбранных Y; считать NaN/Inf невалидными или явно
  отклонять их до формирования отчёта. `TransformCoverage` теперь считает finite-точки и
  отдельно сообщает число NaN/Inf; отдельный regression и JSON roundtrip добавлены. Семантику
  общей маски, алгоритмически обработанных точек и padding ещё нужно согласовать.
- [x] **P2: не переименовывать исторический provenance шаг при создании ветки.** При
  `mass -> rolling_mass -> sg_mass` копировать историю без изменения output предыдущего шага
  и добавлять новый шаг для `sg_mass`; регрессия проверяет вход/выход каждого шага.
- [x] **P2: проверить typed CSV roundtrip nullable данных.** Тестирует rolling-колонку с
      ожидаемым ведущим null, произвольную колонку с пропусками внутри, полностью null-колонку,
      высоту frame, точные позиции значений/null и восстановление provenance после открытия.
- [x] Усилить quality-регрессию на известном сигнале: требовать уменьшение roughness при
      удалении известной высокочастотной составляющей, а не только конечность чисел.

## P2: GUI и синхронизация состояния

- [ ] Сократить дублирование фасадов `TGADataset -> TGAExperiment -> TGASeries -> PlotModel`.
- [x] Закрепить синхронизацию `TGASeries` и `PlotCurve`: Undo после in-place операции пересэмплирует
      оставшиеся кривые; если Undo удалил исходную колонку производной, её кривая удаляется,
      а доступная кривая опыта вновь выбирается. При ошибке пересэмплирования частичные/устаревшие
      кривые не остаются на экране.
- [x] Исключить stale plots после переименования/удаления колонок и удаления опыта; при удалении
      опыта индексы оставшихся кривых пересчитываются.
- [x] Проверить `unwrap()` в пользовательских GUI-сценариях: оставшиеся вызовы находятся
      в `#[cfg(test)]`; обязательные настройки и выходы Golden Pipeline обрабатываются через
      `Result`/`Option` с сообщением пользователю.
- [x] Сделать ошибки `TGADomainError` и `TGAGUIError` реализующими `Display`/`Error`
      и выводить их человекочитаемый текст в основные пользовательские статусы.
- [ ] Продолжить разделение крупного `model_handlers.rs` по сценариям. Блок публикации fitting-
      результатов вынесен в `model_handlers/model_handler_results.rs`; data management,
      preprocessing, plotting и kinetic methods пока остаются в фасадном модуле.
- [ ] Удалить GUI-заглушку `TODO: Implement Criado master curve analysis` и
      `todo!()` для оценки предэкспоненциального фактора Kissinger либо скрыть незавершённые действия.
- [ ] Исправить повреждённую кодировку русских комментариев и строк интерфейса.
- [x] Уточнить границу между встроенным `egui_plot` и `kithe_plot`: первый отображает живые
      интерактивные кривые, второй является отдельным редактором подготовленных к публикации
      изображений и не меняет рабочее состояние графиков.
- [ ] Добавить end-to-end GUI-тесты основных пользовательских маршрутов:
      импорт, binding, preprocessing, построение серии, запуск метода, экспорт результата.

## P2: provenance колонок и качество фильтрации

- [x] Вынести provenance колонок в отдельный модуль и хранить цепочку преобразований рядом с `TGADataset`.
- [x] Для smoothing/filtering по умолчанию создавать новую колонку; in-place режим оставить явным вариантом.
- [x] Показывать provenance и quality report в GUI Column Manager для выбранной колонки.
- [x] Добавить synthetic-data сценарии с шумом и выбросами для сравнения качества фильтрации по метрикам.
- [ ] Проверить, что цепочка `RAW -> SG -> LOWESS -> ...` не теряется при повторных преобразованиях и `undo`.
      Сохранение цепочки при последовательных преобразованиях покрыто; отдельно завершить проверку
      восстановления provenance после нескольких undo и CSV round-trip.

## P2: тестирование и инварианты

- [ ] Собрать общие проверки pipeline в reusable test helpers вместо повторяющихся проверок.
- [ ] Расширить property-based тесты: отдельно закрыть монотонность сетки и roundtrip
      сериализации metadata.
      [x] Генерируемые последовательности add/rename/drop/undo проверяют равенство frame/schema,
      длины строк, bindings, provenance и согласованность operation History; случайные push/rename/
      drop/duplicate-ID проверяют порядок опытов и индекс серии.
- [ ] Довести матрицу граничных данных для `null`, NaN, infinity, пустых колонок и одной строки.
      [x] Уже покрыты невалидные значения времени/фильтров, пустые агрегаты и baseline,
      повторяющиеся timestamps, немонотонная/дублирующаяся conversion и dt-grid длиной < 2.
      Осталось явно проверить однострочный dataset для материализации и пользовательских операций.
- [x] Добавить тест на отклонение повторяющегося experiment id без повреждения индекса.
- [x] Внешнее повреждение `exp_map`/`experiments` невозможно через публичный API:
      поля приватные, доступ к опытам только read-only; тесты проверяют индекс после
      добавления, переименования и удаления.
- [x] Добавить series CSV roundtrip-тест всех вариантов `Unit`, `ColumnNature` и
      `ColumnOrigin`; bindings проверяются отдельно, включая `R2`.
- [ ] Разделить быстрые unit-тесты, численные regression-тесты и тяжёлые synthetic/integration tests.
      Property-based проверки пока остаются частью unit test target.
- [x] Убрать тестовые модули из публичного production API: test-only модули подключаются через
      `#[cfg(test)]` и `pub(crate)`. Публичный `testing_mod` оставлен, так как synthetic generation
      используется также GUI и production-сценариями.
- [ ] Проверить, что сборка библиотеки не компилирует ненужные тестовые генераторы и GUI harness.
- [ ] Настроить CI-матрицу минимум для `cargo fmt`, `cargo check`, unit tests и документационных тестов.

## P3: API, структура и документация

- [ ] Разбить `one_experiment_dataset.rs` на модули: errors, units, schema, history, I/O,
      materialization и core dataset.
- [ ] Разбить `experiment_series_main.rs` на core series, persistence, transform facade
      и metadata.
- [ ] Удалить массовые шаблонные комментарии вида “API method in the facade” и заменить
      их документацией реального контракта, ошибок и побочных эффектов.
- [ ] Привести имена к Rust conventions (`dT_dt`, `E`, `R2`, `from_C_to_K` и подобные).
- [ ] Устранить дублирующие или неоднозначные варианты ошибок (`NoDimensionless`,
      `AlphaNotFound`, `EtaNotFound`) после фиксации терминологии.
- [ ] Добавить публичную схему рекомендуемого TGA pipeline с единицами на каждом шаге.
- [ ] Документировать момент перехода `LazyFrame -> DataFrame -> Vec/ndarray` и стоимость collect.
- [ ] Определить стабильную публичную prelude/API-поверхность experimental kinetics.
- [ ] Пометить экспериментальные API как нестабильные и зафиксировать правила semver.
- [ ] Добавить архитектурную диаграмму потока:
      `TGADataset -> TGAExperiment -> TGASeries -> UnitedDataset -> KineticDataView -> ConversionGrid`.

## Статус прежней очереди работ

Прежний порядок работ устарел: единицы производных, материализация с общей null-маской,
контракт `alpha/eta`, проверки длин `ExperimentData` и часть CSV metadata round-trip уже
выполнены. Оставшиеся задачи перечислены в актуальных разделах ниже; этот исторический список
не следует использовать как текущий план.

## Текущая итерация: время и сортировка
- [x] Добавлен `TimeMonotonicityReport` для активной time-колонки: null / NaN / inf / duplicate / decreasing.
- [x] `monotony_of_time_check` сохранён как тонкая совместимая обвязка над новым отчётом.
- [x] `sort_by_bound_time` переведён на lazy sort Polars без лишней materialization.
- [x] Сортировка по времени протянута через `TGAExperiment`, `TGASeries` и GUI.
- [x] Кнопка `Check time monotonicity` в GUI пишет человеческую диагностику.
- [x] Кнопка `Sort by time` сортирует эксперимент и пересобирает живые графики.
- [x] Добавлены тесты на структурированный отчёт времени, отказ при invalid time и сохранение row alignment после сортировки.

## Ближний круг: согласованность схемы и входных данных
- [x] `TGADataset::materialize` применяет общую маску к grid и выбранным колонкам:
      пропуск `null` сохраняет построчное соответствие и штатно обрезает края производных.
- [x] `materialize_vertical_column_by_name` и `materialize_struct_field_by_name` тоже проверяют `null` перед сборкой числовых векторов.
- [x] Добавлены тесты на общую маску, совместное удаление краевых `null` производных,
      нечисловые значения и немонотонное bound-time.
- [x] Зафиксировать инвариант схемы и `ColumnNature`: schema binding выбирает ровно одну
      активную колонку роли, а `ColumnNature` остаётся повторяемой классификацией. Проверить
      создание, переименование, удаление, фильтрацию и импорт; повторный binding очищает
      конфликтующую активную ссылку, а импорт восстанавливает природу активных колонок.
      Добавлены регрессионные тесты на повторяемую Nature и сохранение активного binding.
- [x] Проверять согласованность длин предоставленных векторов `ExperimentData` перед
      стандартными runners и conversion-grid расчётами; несовпадение покрыто тестом.
- [x] Закончить контракт CSV round-trip `ColumnNature`/`ColumnOrigin` для single-dataset и
      series CSV. Сохранить существующее восстановление bindings, сделать новые поля совместимыми
      со старыми файлами и закрепить оба направления round-trip тестами.
- [x] Исправить регрессии `golden_pipeline_test2` и `two_component_decay_shape`: первый тест
      дифференцирует `alpha` через `derive_dalpha_dt`, второй использует параметры, дающие
      измеримые ранний спад и медленный хвост.
- [ ] Исправить действия над выбранной GUI-кривой: использовать X/Y из описания выбранной
      кривой, а не общий `oneframeplot` эксперимента. Проверить сценарий с `T vs t` и `m vs t`.
- [x] Базовые `bind_*`-операции переведены на mutable-путь без лишнего клонирования `TGAExperiment`
      на уровне `TGASeries`: `bind_time`, `bind_temperature`, `bind_mass`, `bind_column`.
- [ ] Устранить клон `TGAExperiment` в `TGASeries::transform_by_id`: фасад сейчас клонирует
      эксперимент перед передачей в consuming closure.

## Текущая итерация: fitting

- [x] Закрепить контракт `fitting.rs` как численного слоя fitting:
      `Fit` получает два вектора `x/y`, выбирает модель `FittingModelName`, запускает LM или VARPRO,
      возвращает карту коэффициентов, `R2` и умеет вычислять `fitted_y` через `evaluate_solution`.
- [x] Добавить доменный wrapper для fitting одного эксперимента в `TGASeries`.
      Вход: `experiment_id`, `x_col`, `y_col`, `FittingModelName`, настройки tolerance/max_iter/initial_guess
      и опциональное имя выходной колонки.
      Важно: fitting работает только внутри одного эксперимента, без смешивания колонок из разных опытов.
- [x] Для входа использовать существующую материализацию колонок одного эксперимента.
      Базовый путь: найти `TGAExperiment` по id и вызвать `dataset.materialize(x_col, &[y_col])`;
      при необходимости добавить более удобный helper, который возвращает согласованные `Vec<f64>` для пары колонок.
      Проверить отсутствие потери выравнивания строк, `null`, NaN, infinity и несовпадения длины `x/y`.
- [x] Для выхода использовать `TGASeries::add_column_from_vec`, который уже оборачивает
      `TGADataset::add_column_from_vec`.
      Имя по умолчанию: `fit_<model>_<y_col>`, например `fit_linear_mass`.
      При конфликте имени использовать существующую политику уникальности или вернуть понятную ошибку.
- [x] Определить metadata для fitted-колонки.
      Единица fitted-y должна наследоваться от исходной `y_col`.
      `ColumnOrigin = NumericDerived`.
      `ColumnNature`: временно можно использовать `Unknown`, но лучше ввести явную природу вроде
      `FittedCurve`/`FittedY`, чтобы Column Manager и export не теряли смысл результата.
      Provenance должен хранить модель, x/y источники, коэффициенты, `R2`, tolerance/max_iter и operation id.
- [x] Добавить структуру результата fitting на уровне KiThe, например `FitColumnResult`:
      experiment id, x/y/output column names, model name, coefficients in display order,
      `R2`, used method (`LM`/`VARPRO`), iteration/settings summary.
      Она нужна и тестам, и GUI pretty-print таблице.
- [x] Добавить тесты интеграции с `testing_mod.rs`:
      одноэкспоненциальный isothermal experiment -> `FittingModelName::DecExp`;
      двухкомпонентный isothermal experiment -> `FittingModelName::TwoExp`.
      Проверки: fitted column появилась в нужном эксперименте, длина совпадает с исходным dataframe,
      коэффициенты близки к синтетическим параметрам, `R2` высокий, fitted curve материализуется обратно.
- [x] Для двух экспонент учитывать неидентифицируемость порядка компонент.
      Тест должен сравнивать пары `(amplitude, rate)` как неупорядоченное множество или сортировать по rate,
      иначе корректный fit может падать из-за перестановки экспонент.
- [x] Расширить негативные тесты:
      неизвестный experiment id, отсутствующая x/y колонка, пустые данные, несовпадающие длины,
      конфликт имени выходной колонки, неверная длина initial_guess.
      Также покрыто: NaN/inf во входе.
- [x] Подключить GUI в `Kinetic Methods -> Fit Model` вместо текущей заглушки.
      Окно должно содержать выбор эксперимента, два выпадающих списка `x` и `y`,
      выбор модели, optional output name, поля tolerance/max_iter и initial guess.
- [x] В GUI показывать результат fitting таблично:
      коэффициент / значение, `R2`, выбранный backend, имя созданной fitted-колонки.
      После успешного fit автоматически добавить plot `fitted_y vs x` и обновить Column Manager.
- [x] Добавить GUI smoke/scenario tests:
      меню `Kinetic Methods -> Fit Model` открывается,
      выпадающие списки заполняются колонками выбранного эксперимента,
      synthetic one-exp dataset можно fit-нуть и получить новую fitted-колонку/кривую.
      Покрыто: egui-smoke открытия окна и `PlotModel` scenario fit -> новая fitted-колонка и видимая кривая.

## Ревизия основного KiThe: найденные риски и направления развития

Этот раздел относится только к production-коду KiThe в `src/Kinetics/experimental_kinetics/`
и `src/gui/experimental_kinetics_gui/`. Это не план сокращения standalone-крейта.
Пункты ниже получены при статическом чтении кода; прежде чем менять численные контракты,
нужно подтвердить их независимыми тестами и сверить с API RustedSciThe/Polars.

### P0: научная корректность и сохранность данных

- [x] Зафиксировать единый контракт единиц на входе кинетических методов.
      `KineticDataView` содержит числовые векторы, но не сохраняет единицы исходных колонок;
      формулы методов при этом предполагают конкретные размерности. Проверить и описать
      требования к температуре (K), времени и скоростям (`/s`, `/min`, `/h`), нагреву
      (`K/min` и т. п.). На границе подготовки данных либо нормализовать значения,
      либо отклонять неподходящие/смешанные единицы с понятной ошибкой.
- [x] Проверить все пути построения `KineticDataView` на Celsius и несовпадающие единицы
      времени/скорости между опытами. Добавить тесты с физически эквивалентными наборами
      данных в разных единицах: после нормализации результат метода должен совпадать.
- [x] Согласовать индексацию интервалов Vyazovkin: `dt[:, j]` хранит интервал
      `time[:, j+1] - time[:, j]`, а conversion-слой `k` использует `dt[:, k-1]`.
      Добавлен тест матрицы на неравномерной сетке; обе реализации решателя индексируют
      предыдущий интервал явно.
- [x] Vyazovkin возвращает ошибку, если ни один кандидат энергии невалиден; `steps < 2`,
      не конечные границы и `e_min >= e_max` отклоняются до расчёта.
- [ ] Добавить регрессионный тест, что методы, которым нужна только температурная колонка,
      принимают корректный неизотермический view через validated runner, а изотермические
      методы отдельно требуют `isothermal_temperature`. В `check_requirements` проверки уже разделены.
- [ ] Проверить единицы fitted rates в sublimation workflow: убедиться, что значения
      действительно переводятся в `/s`, прежде чем колонке назначается `Unit::PerSecond`.
      Тестировать эквивалентный сигнал с исходной скоростью на минутной и секундной шкале.
- [x] `TGADataset::materialize` материализует сетку и выбранные колонки с одной общей
      маской строк: строки с `null` пропускаются совместно, выравнивание сохраняется,
      штатные края производных/сплайнов обрабатываются без глобального запрета на `null`.
- [ ] Проверить атомарность неуспешных операций: ошибка валидации/вычисления не должна
      оставлять частично изменённый frame, schema, provenance, History или undo stack.
      В первую очередь проверить многоколоночный LSQ spline, fitting и составные действия GUI.

### P1: доменные инварианты, History и provenance

- [ ] Завершить аудит всех операций изменения данных на согласованный контракт:
      pre-change snapshot, запись в History и согласованные schema/provenance только после
      успешного изменения. Hampel, SG, LOWESS, rolling mean и spline/resampling уже создают
      snapshot и запись History; проверить оставшиеся операции и атомарность составных действий.
- [x] Определить и тестами закрепить семантику `undo_last` для нескольких последовательных
      undo. History должна ясно различать исходную операцию и каждое её обращение; snapshot,
      operation id и сообщение для GUI не должны описывать отмену не той операции.
- [x] Исправить binding-инварианты: bind-методы проверяют наличие колонки и допустимую
      единицу, обновляют активную ссылку и Nature, сохраняя provenance существующей колонки.
- [ ] Свести bind-методы к общему внутреннему пути; дополнительно проверять числовой dtype
      и добавить регрессию сохранения origin/provenance при перепривязке.
- [ ] Обеспечить уникальность `ExperimentMeta::id` при любой мутации. `push`, `set_experiment_id`
      и `transform_by_id` проверяют дубликаты, но публичные `experiments`/`exp_map` позволяют
      напрямую нарушить согласованность индекса.
- [ ] Ввести единый preflight выходных имён колонок для всех преобразований. Проверить
      `out_col == input`, совпадение с другой существующей колонкой, повтор имён в пачке,
      rename и экспорт. Перезапись in-place разрешать явно; остальные конфликты возвращать
      как типизированную ошибку до изменения состояния.
- [ ] Сохранить семантику происхождения при rename и сериализации. `rename_output` сейчас
      может менять имя результата во всех шагах истории колонки; определить, должны ли
      старые шаги сохранять исторические имена. CSV серии сохраняет часть metadata, но
      нужно отдельно решить и протестировать round-trip полной provenance/quality-цепочки,
      если CSV позиционируется как формат восстановления проекта.
- [ ] Проверить составные операции, где несколько внутренних методов могут создать
      несколько undo-снимков либо подавление снимка может случайно распространиться на
      следующую независимую операцию. Убрать неявный latch-контракт или строго покрыть его
      тестами ошибок и последовательных вызовов.

### P1: численная валидация и типизированные ошибки

- [ ] Добавить общую валидацию численных входов методов: конечность значений, длины,
      минимум точек, строго возрастающее время/conversion там, где требуется, положительный
      шаг и допустимый диапазон `alpha/eta`. Проверять до интерполяции, логарифмов,
      `1/T`, деления и построения сетки.
- [ ] Завершить защиту входных данных фильтров от NaN/inf. Для Hampel валидируются нечётное
      окно и его длина, но значения не проверяются до `hampel_median`, где
      `partial_cmp(...).unwrap()` всё ещё может паниковать на NaN.
- [x] Проверить LSQ/spline-resampling, если `n_points > исходного числа строк`, если
      `degree`/число узлов несовместимы, вход содержит null/non-finite или выходная сетка
      длиннее исходного frame. Сейчас код дополняет результат до исходной длины через
      `n - n_new`; предусмотреть явную политику длины вместо риска underflow.
- [ ] Добавить regression-тест передачи заданных `tolerance` и `max_iter` в VARPRO.
      Настройки уже передаются в `UniversalFitting`, но отдельной проверки этого контракта нет.
- [ ] Развивать `TGADomainError` в сторону классифицируемых причин: неверные параметры,
      недопустимые данные/единицы, отсутствие сходимости, ошибка solver и нарушение
      инварианта. Сохранять source ошибки backend и контекст experiment/column/operation;
      не заменять ошибки общим `InvalidOperation(String)` там, где потребитель может
      программно отреагировать на причину.
- [ ] Проверить panic/unwrap в production-пути численных методов и генерации данных.
      Особенно проследить цепочки, где ошибка конфигурации/solver игнорируется, а позднее
      извлекается результат через `unwrap`; такие случаи должны возвращать доменную ошибку.

### P2: производительность и отклик GUI

- [ ] Измерить число и стоимость `LazyFrame::collect()` в preprocessing, фиттинге,
      kinetic methods и Column Manager. Составить бенчмарки на длинных опытах и серии
      опытов; отдельно измерить время открытия менеджера и обновления нескольких колонок.
- [ ] Уменьшить повторную материализацию preview-данных: Column Manager сейчас может
      семплировать изменённые колонки по одной, а каждый sample собирает весь frame.
      Рассмотреть один общий collect/select на эксперимент и вычисление previews для всех
      dirty columns за один проход.
- [ ] Исправить жизненный цикл dirty-column markers: если sampling завершился ошибкой,
      маркеры нельзя терять до успешного обновления кэша. Тест: заполнить кэш, изменить
      несколько колонок, смоделировать ошибку sampling, повторить refresh и проверить,
      что все значения обновились.
- [ ] Профилировать копирование числовых массивов в фильтрах/quality-оценке и клонирование
      при `try_transform_by_id`. Разделять затраты дешёвого клона `LazyFrame` и дорогие
      materialize/Vec/DataFrame-копии; оптимизировать только после baseline и без потери
      атомарности при ошибке.
- [ ] Оценить стоимость undo-stack на больших сериях преобразований: размер snapshots,
      глубина хранения, удержание старых lazy plans. Добавить метрики/тест на память либо
      хотя бы benchmark сценария с предельной глубиной undo.
- [ ] Для долгих фильтров, fitting и кинетических расчётов рассмотреть фоновые задачи,
      прогресс и отмену. Результат публиковать только если входная версия dataset не
      изменилась, чтобы устаревший расчёт не перезаписал актуальное состояние.

### P2: GUI, источники колонок и пользовательская диагностика

- [ ] Уточнить поведение GUI при неудачном обновлении таблицы/кэша: показывать ошибку,
      сохранять dirty-state и позволять повторить операцию; не оставлять устаревшие цифры
      без визуального признака.
- [ ] Перед запуском численного метода показывать preflight summary: experiment ids,
      активные источники conversion/rate/temperature, единицы, диапазоны и число точек,
      отфильтрованные/пропущенные значения и причины отказа.
- [ ] Улучшить отчёт об ошибках GUI: сохранять типизированную причину и контекст действия,
      а не показывать только Debug-формат вложенной ошибки. Для операций над несколькими
      опытами сообщать, какой опыт не прошёл и какие предыдущие изменения были/не были
      применены.
- [ ] Проверить генератор синтетических данных на недопустимые параметры до начала
      генерации (например, нулевое число точек и вырожденные параметры распределения).
      GUI должен показывать recoverable error вместо panic.

### P2: качество измерений и тестовая инфраструктура

- [ ] Разделить quality отчёты на две интерпретации: изменение сигнала относительно входа
      и ошибка относительно известного эталона. RMSE к шумному входу и уменьшение roughness
      сами по себе не означают приближение к истинной кривой; UI и логи должны называть
      сравниваемые ряды и не выдавать эвристику за объективную точность.
- [ ] Расширить synthetic-data тесты: для каждого используемого GUI фильтра проверять
      несколько шумов и уровней, сохранность формы/пиков/площади, краевые эффекты, null,
      NaN/inf и качество производной. Не требовать монотонного улучшения каждой метрики
      на каждом сигнале; критерии должны отражать назначение метода.
- [ ] Исправить тест воспроизводимости seed: текущий тест должен включать stochastic noise
      или spikes. Проверять одинаковый результат для одинакового seed, разный для разных
      seed и воспроизводимость серии нескольких опытов.
- [ ] Добавить property/invariant-тесты для DataFrame/schema/provenance/history/index:
      все schema-колонки существуют в frame; bindings указывают на существующие колонки
      подходящей природы; длины материализуемого блока согласованы; id уникальны и индекс
      соответствует вектору; undo восстанавливает данные и метаданные вместе.
- [ ] Расширить негативные и атомарные тесты: ошибочное имя колонки, неверная единица,
      null/non-finite, выходное имя занято, невалидные параметры фильтра/сетки, backend
      error. После каждого отказа проверять неизменность frame, schema, provenance,
      History, dirty markers и глубины undo.
- [ ] Покрыть GUI-сценариями пользовательский маршрут import -> bind -> filter/fit ->
      conversion/rate -> kinetic method -> export; добавить multiple-live-plots и выбранную
      кривую, отмену операции, retry после ошибки и обновление Column Manager.
- [ ] Добавить numerical regression-тесты на аналитически известные случаи и невырожденные
      сетки. Избегать тестов, которые проверяют только «конечный ответ конечен» или просто
      проходят через `unwrap`; сравнивать физический результат и ожидаемые ошибки.

### P3: функции для научной воспроизводимости и QoL

- [ ] Добавить сравнение нескольких веток preprocessing на одном опыте: источник -> набор
      преобразований -> conversion -> rate, с быстрым переключением активной ветки и графиков.
      Пользователь должен явно видеть, какая ветка и колонка сейчас используются методом.
- [ ] Рассмотреть версионированный формат проекта для полного восстановления состояния:
      исходные данные, schema/bindings/units, provenance, параметры операций, результаты
      fitting/методов, активные источники и состояние графиков. CSV оставить простым обменным
      форматом, если полное восстановление через него не является обещанным контрактом.
- [ ] Сделать историю операций в GUI фильтруемой и объясняющей: операция, параметры,
      входные/выходные колонки, единицы, метрики качества, статус undo и ошибка. Поддержать
      копирование отчёта для журнала лаборатории.
- [ ] В методах показывать не только итоговую энергию/кривую, но и диапазон conversion,
      число использованных точек, единицы, критерии исключения данных и диагностику
      качества регрессии/сходимости.
- [ ] Добавить сравнение результатов методов между собой и с доверительными интервалами,
      где это математически обосновано; отдельно обозначить диагностические эвристики,
      которые не являются оценкой неопределённости.

### Рекомендуемый порядок реализации

1. Закрепить единицы и интервальную индексацию kinetic solvers тестами; проверить режимные
   требования и вернуть ошибки там, где сейчас возможно ложное успешное значение.
2. Закрыть инварианты materialize, selected-curve source и атомарность фильтров/History/undo.
3. Добавить property и интеграционные тесты на совместное состояние данных и метаданных.
4. Снять baseline производительности и оптимизировать повторные collect/копирования по
   измерениям.
5. После укрепления контрактов улучшать preflight, GUI-диагностику, сравнение веток и
   формат воспроизводимого проекта.

## Source-list items 7-10 status

- [x] 7. Hampel rejects NaN and infinities in both null-intolerant and null-safe
  paths before mutating history/undo state; median ordering no longer uses an
  unwrap, and overflow in the deviation calculation returns a domain error.
- [x] 8. All binding entry points share numeric-column validation before changing
  metadata, active bindings, provenance, history, or undo state.
- [x] 9. `TGASeries` experiment storage and its ID index are no longer public API;
  controlled mutation methods retain duplicate-ID checks. Unused mutable accessors
  were removed.
- [x] 10. Provenance rename changes only the current terminal step. Series CSV now
  round-trips full provenance and quality reports through optional `#META PROV`
  records while retaining a fallback for older files. VARPRO forwards requested
  tolerance/iteration settings and has a regression test for the configured fit.

## Scientific debt (methodological, not implementation)

- [ ] Document the identifiability limit of the non-isothermal Criado master plot:
      after normalization, `g(alpha) * f(alpha)` is identical for F1 and Avrami A2-A4.
      Therefore, a best-score label among these models does not establish a unique
      reaction mechanism; report and interpret this as an equivalence class unless
      independent evidence or a method with additional discriminating information is used.

## Current integrity pass

- [x] GUI arithmetic resolves its source X/Y from the selected curve and refreshes
  every live curve using that curve's own axes.
- [x] Fallible series mutations run on a candidate experiment and commit only after
  success; duplicate IDs are rejected without changing the stored experiment/index.
- [x] Encapsulate `TGASeries` storage and remove mutable experiment access that could
  desynchronize IDs from the index. `push` and ID changes update the index directly.
- [x] Make New Experiment's mass/temperature/time binding batch atomic on failure.
- [x] Keep `cut_interval` data change, History record, and undo snapshot aligned.
- [x] Roll back a newly imported experiment and its curves when sampling, binding,
  or default-plot creation fails; cover the failure path with a GUI-domain test.
- [x] Preserve both the original import failure and rollback failure in the returned
  GUI error so the main status can report the complete failure.
- [x] Route Column Manager status messages, including cache-refresh failures, to the
  main system-message label with an explicit severity.
- [x] Make Column Manager bulk deletion a single validated domain transaction with
  one undo snapshot/History entry; a failed batch leaves columns and plots unchanged.
- [x] Return a settings error for missing/non-positive plot sample counts instead
  of panicking; locate a rebuilt curve by its X/Y identity rather than mutating the
  last vector entry. Add GUI regression tests for both cases.
- [ ] Audit remaining multi-step GUI workflows for rollback of earlier steps when
  later processing or export preparation fails.

## Production readiness review

### P1: Data integrity and recoverable failures

- [ ] Complete the silent-error audit for numerical helpers and kinetic methods.
  Rolling mean now returns collection/extraction failures; Criado interpolation
  failures and missing fitting R2 now return typed errors. Quality reports can
  now explicitly be unavailable without inventing numeric values, but audit all
  filter paths and ensure each unavailable status reaches the GUI system label.

- [x] Make the Golden Pipeline atomic across source processing, optional output
  experiment creation, null cleanup, ID validation, optional source deletion,
  and plot refresh. A failed step must leave source data, series membership,
  History, undo state, and existing plots unchanged.
- [x] Define and test save-to-new semantics: when the source is retained, it must
  remain unchanged; when replacement is requested, commit the completed output
  and remove the source in one transaction.
- [ ] Complete the audit of production panics and failure paths reachable through
  user input. Completed: active-role operations and calibration return typed errors;
  invalid plot sample counts, kinetic regression inputs, Criado scores, and
  synthetic-generator noise distributions no longer panic. Synthetic-series
  generation also preflights IDs so a collision cannot append only part of a batch.
  Numeric extraction now propagates Polars type errors, and missing VarPro model
  definitions return a fitting error instead of panicking. Synthetic fixture file
  writes now return I/O errors to callers rather than unwrapping them; invariant
  assertion helpers are compiled only for tests.
  Remaining: audit interpolation/assertion helpers outside Criado and the rest of
  public numerical entry points, separating invariants from external input.
- [x] Make null-edge trimming and explicit edge trimming fallible: Polars
  collection errors propagate, requested columns are validated before mutation,
  and empty column selections return an error rather than silently trimming
  nothing. Use saturating arithmetic for requested edge counts.
- [x] Fix the CSV-with-units importer temporary-file lifetime. Import must return
  filesystem errors rather than panic, must not leak the temporary file/handle,
  and must retain the imported data after the temporary source is released.
- [ ] Add regression tests for pipeline ID collision, null-cleanup failure,
  missing binding/calibration, import I/O failure, and GUI plot-refresh failure;
  assert the complete pre-operation state is preserved on each error.
- [ ] Ensure every user-triggered `Result` failure reaches the main system-message
  label with an actionable typed message. Golden Pipeline, kinetic-method, and
  Column Manager statuses now publish there; import rollback failures preserve both
  causes. Continue auditing remaining menus, filters, and multi-step workflows.

### P2: Scientific validation, API contracts, and GUI resilience

- [ ] Bind Golden Pipeline quality feedback to the exact operation and source/
  output columns produced by that run, not a search through historical provenance.
- [x] Correct `resample_all_columns`: it evaluates each curve at the requested X
  coordinates and validates the grid and source time domain.
- [x] Route public numerical-column insertion through the dataset API that also
  maintains schema, provenance, History, and undo; `with_array1_column` now uses
  that path, validates row count, and frame/schema fields are crate-private with
  public read-only getters.
- [x] Establish domain and GUI non-isothermal release-gate fixtures with known
  Arrhenius parameters, a cold start, sufficient conversion overlap, and
  explicit Ea tolerances. Both gates exercise mass/eta/rate preprocessing and
  require all five applicable methods to recover Ea within 8%. In the broader
  noisy matrix, only the expected non-monotone-conversion precondition rejection
  is accepted; any other method error fails the test.
- [x] Reproduce the large OFW/KAS/Starink bias through the domain API and
  compare against differential Friedman and Vyazovkin. The bias is not caused
  by GUI routing, noise, SG filtering, or the conversion baseline. It comes
  with the short fixture initializing conversion at 500 K despite a nonzero
  Arrhenius rate there: the integral approximations assume negligible reaction
  below the measurement start, so this hot-start fixture likely violates their
  lower-bound assumption. Extending the run at the same start does not remove
  the bias; starting at 350 K does. No kinetic formula was changed. Keep the
  hot-start fixture as a diagnostic and use physically valid cold-start data
  for the recovery gate. A broader reference-method study remains scientific
  follow-up before generalizing this explanation beyond this generator model.
- [ ] Represent unavailable diagnostics (for example Vyazovkin regression R2)
  as unavailable, not a numeric zero; report optimization/convergence diagnostics
  separately from regression quality.
- [ ] Validate filters against clean synthetic references using derivative
  error, peak location/height, area distortion, endpoints, and nonuniform time.
  Keep signal-change/roughness metrics distinct from accuracy against truth.
- [x] Add operation-sequence property tests for frame/schema/provenance/history/
  series-index consistency and metadata round trips. Generated tests cover
  add/rename/drop/undo, time sorting with row alignment, metadata enum variants,
  and arbitrary escaped comments.
- [ ] Exercise GUI workflows across viewport sizes, scaling, focus, scrolling,
  modal errors, and rollback; measure accessibility-tree tests against actual
  user-visible interaction.

### P3: Performance and product workflow

- [ ] Measure collection/materialization, multi-curve refresh, Column Manager,
  common-grid methods, long processing chains, and undo memory before optimizing.
- [ ] Bound undo by retained memory as well as snapshot count; expose the limit
  and behavior clearly to the user.
- [ ] Move long-running fitting/kinetic calculations to cancellable background
  work and reject results computed from stale dataset versions.
- [ ] Improve user-facing error messages while preserving typed error sources
  and detailed logs.
- [ ] Add a versioned project format for restoring raw data, units/bindings,
  provenance, operation parameters, fit results, and plot state. Keep CSV as an
  exchange format unless full-session restoration is explicitly supported.
- [ ] Add a method preflight summary for selected inputs, units, conversion
  range, rejected rows, and reasons calculation cannot proceed.

### Suggested implementation order

1. Complete P1 transaction boundaries and panic-free failure paths.
2. Add strict regression tests for atomicity and state preservation.
3. Resolve scientific discrepancies and strengthen quantitative release gates.
4. Measure performance, then optimize evidence-backed hotspots.
5. Improve async GUI execution, diagnostics, and project persistence.

## Errors and test-quality backlog

- [x] Add typed domain errors for filter parameters, nonnumeric columns, invalid
  numeric values, incompatible units, and non-convergence; add a context wrapper
  whose `Error::source` preserves the typed cause. Hampel/binding/statistics now
  use typed variants.
- [ ] Apply experiment/column/operation context consistently at series and method
  boundaries; migrate remaining backend and unit failures from generic strings.
- [x] Strengthen the seed reproducibility test with Gaussian mass/temperature noise:
  identical seeds match and a changed seed changes both generated signals.
- [x] Cover selected-curve behavior with multiple live curves, filter undo, output
  name conflicts, nonuniform time-grid construction, and failed-operation atomicity.
- [x] Verify per-experiment mixed-unit normalization and compare optimized
  Vyazovkin against the pairwise reference on nonuniform time steps.
- [x] Verify different null rows across requested columns are removed with one
  shared mask while preserving each retained row's alignment.
- [x] Make linear regression, Pearson correlation, and covariance reject mismatched,
  insufficient, non-finite, or degenerate inputs with domain errors; kinetic solvers
  propagate failures instead of producing NaN coefficients. Residual standard error
  is explicitly unavailable for a two-point fit.
- [x] Report isoconversion layers skipped for degenerate regressions in the result
  and publish those diagnostics in the main GUI status; fit valid paired values only.
- [x] Remove Criado's partial-comparison unwrap and guard empty/non-finite model
  rankings; empty experiment rankings no longer panic in the frequency summary.
- [x] Make Kissinger peak-window detection and peak extraction fallible for empty,
  non-finite, non-positive, or misaligned grids instead of unwrapping/indexing.
- [x] Replace Criado interpolation assertions with validated errors; preserve
  endpoint clamping and accept non-decreasing conversion grids with plateaus.
- [x] Add known-shape synthetic regressions measuring derivative peak height and
  location, relative area distortion, and derivative RMSE against the clean signal
  for rolling mean, Hampel, Savitzky-Golay, and LOWESS under periodic/impulse noise
  and drift/flicker noise.
- [ ] Extend physical-fidelity checks to spline/resampling and any remaining GUI
  filters, then broaden noise profiles while keeping method-appropriate tolerances
  instead of demanding every metric improve monotonically.
- [x] Add property tests for frame/schema/provenance/history/index invariants and
  metadata serialization round-trips across operation sequences; see the generated
  lifecycle, monotonicity, and series CSV properties in `invariant_tests.rs`.
- [ ] Add benchmarks for long processing chains, multi-curve refresh, Column Manager
  opening, common-grid construction, and memory growth across undo snapshots.

## Future Workflow Improvements

- [ ] Provide a method preflight report with chosen sources, units, conversion
  range, rejected rows, and specific reasons a calculation cannot proceed.
- [ ] Support explicit comparison and selection of preprocessing branches from raw
  mass/temperature through smoothing, conversion, and rate.
- [ ] Design a versioned project format that restores provenance and operation
  parameters; keep CSV focused on data exchange.
- [ ] Move long calculations to cancellable background tasks and publish results
  only if their source dataset version is still current.
- [ ] Separate quality metrics describing signal change from accuracy against a
  known reference; low error relative to noisy input is not proof of filter quality.
- [x] Audit output-column paths for collision-safe naming and matching
  History/provenance/undo record; add negative tests for occupied names.
- [x] Add series invariant tests covering push, remove, rename, failed transform,
  serialization round-trip, and ID-index agreement after each operation.

## Fitting: staged reconstruction and extrapolation

- [x] Preserve a reusable RustedSciThe `FittedModel` after fitting; fitting and evaluation are separate stages.
- [x] Fit each requested dependent column once against the combined observations on both sides of an excluded gap. Report joint R2 and left/right residual diagnostics; never ask the user to choose between separate left/right coefficient sets.
- [x] Keep each fit session tied to experiment, X/Y columns, model, selected training window, excluded gap, units, and the source data used for the fit.
- [x] Build one explicit X evaluation grid for the whole batch. Every fitted model in a multi-column reconstruction evaluates at exactly those same X values.
- [x] Support two explicit evaluation modes: extrapolation strictly outside the fit domain, and reconstruction of an internal interval with a user-specified number of missing samples.
- [x] Preview fitted metadata and evaluated values before committing. R2 is always visible, but the decision to use a fit remains with the user.
- [x] Never add placeholder/null samples to the source experiment. Preserve raw data and create a complete reconstructed experiment containing X plus every selected dependent column on a sorted, unique grid.
- [x] Apply the completed batch explicitly from Column Manager as one atomic operation; retain model parameters, R2, evaluation mode/range, units, and source columns in provenance/history.
- [x] Add domain tests for joint left+right fitting, common-grid evaluation across multiple columns, extrapolation boundaries, missing-point counts, duplicate output validation, duplicate experiment IDs, provenance, and source immutability.
- [x] Add egui_kittest workflows for fit -> inspect R2 -> fit a second column -> evaluate on a shared grid -> preview -> commit from Column Manager, including a real time/temperature/mass gap; verify the source is unchanged, reconstructed curves are shown, and the new experiment can be dropped.

## P2 status update: invariants, History, and CI

- [x] Prove failure atomicity for multi-column LSQ after an earlier output column has already been computed: the original frame, schema bindings/provenance, History, undo depth, and series membership remain identical.
- [x] Prove failed fitting does not publish a partial fitted column or alter frame/provenance/History/undo; reject non-finite or misaligned fit output before commit.
- [x] Make fit-and-plot reject invalid sampling configuration before fitting. For reconstruction-and-plot, a failed plot build removes the newly inserted experiment, restores affected curves and viewport state, and keeps the evaluated batch available for retry.
- [x] Reconcile the earlier P2 checklist: property coverage, one-row boundaries, tiered test execution, CI checks, and production-library compilation are implemented below. Consolidating duplicate test helpers remains optional maintenance, not a data-integrity gate.
- [x] Reconcile the stale Hampel NaN panic note: the median uses `f64::total_cmp`, and both standard/null-safe entry points reject non-finite input before changing History or undo state; dedicated NaN/infinity regression tests cover this.
- [x] Cover a one-row dataset through `materialize`, a data operation, History, and undo.
- [x] Make `with_array1_column` validate row count and update frame, schema, provenance, History, and undo as one operation; test add, replace, undo, and failure without mutation.
- [x] Add generated monotonicity/sorting checks that verify every column remains row-aligned.
- [x] Add generated series CSV round-trip checks for free-form metadata, Unit, ColumnNature, ColumnOrigin, and provenance.
- [x] Split CI execution into fast invariant properties, numerical regressions, the complete experimental-kinetics domain suite, and a library documentation build. Windows test-tier jobs run one at a time because the suite creates many temporary CSV fixtures.
- [x] Prevent external callers from mutating `TGADataset.frame` or `TGADataset.schema` without a journaled domain operation; expose read-only getters.
- [x] Audit internal frame/schema mutation paths. Imports, derived columns, filters, row operations, fitting/reconstruction, series construction, and undo record their corresponding operation; plot selection and experiment-level descriptive metadata do not alter dataset frame/schema and intentionally remain outside this History.
- [x] Treat continuation-preview column selection/casting as part of the final `append_continuation` transaction: the intermediate dataset is not published, and the committed result records the append operation.
- [x] Reconcile high-risk stale entries above: selected-curve operations read their X/Y names from the selected `PlotCurve`; `tier3_selected_mass_smoothing_preserves_temperature_curve` covers the two-curve case. The candidate clone in `transform_by_id` is intentionally retained for rollback on closure errors and ID conflicts. `TGASeries` storage/index are private and ID mutations are validated.
- [x] GUI post-commit plot policy: successful scientific/data mutations are never rolled back solely because a plot cannot be built. Keep the committed frame, History, and undo snapshot; remove stale/partial curves and show a typed warning in the main system-message path. Applied to data refresh, new-column plotting, import, continuation, fitting/reconstruction, IVP output, and fitted sublimation rates. Regression coverage verifies committed data and History survive a forced plotting failure.
- [ ] The repository-wide `cargo fmt --all -- --check` currently fails on pre-existing formatting in experiment-series files. Keep the new invariant/materialization files formatted; broaden the gate after the existing formatting backlog is resolved.

## Isothermal thermal-condition support

- [x] Define and validate an explicit experiment thermal-mode contract. Keep
  measured temperature-column availability separate from whether the experiment
  is isothermal; an isothermal experiment may have no measured T column or may
  retain a noisy sensor column. Preserve compatibility with existing metadata
  and CSV round trips deliberately rather than inferring mode from column names.
- [x] Build kinetic input for isothermal experiments from the declared
  isothermal temperature in metadata when no T column exists. Normalize that
  scalar to Kelvin and provide the constant temperature vector required by
  isothermal methods without materializing a fake measurement column.
- [x] Align kinetic method requirements and requested column natures. Isothermal
  methods must not require a measured temperature column when metadata supplies
  the temperature; non-isothermal methods must require a measured temperature
  series and the method-specific heating metadata. Reject incompatible modes
  with a clear domain error before numerical work.
- [x] Split Golden Pipeline's shared time/mass/conversion processing from its
  thermal branch. For isothermal input, do not require temperature binding,
  Celsius conversion, temperature spline input, or dT/dt. Preserve and process
  a measured T column only when present and requested. Keep the existing
  non-isothermal temperature and dT/dt behavior covered as a regression.
- [x] Add domain tests for: t/m-only isothermal data with metadata temperature;
  isothermal data with a measured, nearly constant T column; missing both T and
  isothermal metadata; method/mode incompatibility; Golden Pipeline with and
  without a measured T column; and unchanged non-isothermal results. Verify
  units, row alignment, schema, History, undo, and metadata serialization.

## Numerical-core audit: correctness and scientific validation

This section records concrete findings from a static review of the production
`experimental_kinetics` domain. It does not claim that every scientific concern
below is already a demonstrated bias; items marked as validation work need an
independent numerical reference before changing the algorithm.

### P0: plausible but incorrect numerical results

- [ ] Fix conversion-window selection in `SublimationMethod::solve`. Missing
  lower/upper bounds currently fall back to the first/last sample, so a window
  outside the measured conversion range can silently regress the whole curve.
  Select points by the actual conversion mask, keep temperature/rate aligned,
  validate the requested window and report the number/range of accepted points.
- [ ] Replace the tautological expected-vs-actual assertion in the sublimation
  test (`expected` and `actual` currently use the same expression) with an
  independently calculated expected rate and a disjoint-window regression case.
- [x] Unify range handling in `ConversionGridBuilder` interpolation paths.
  All grid builders now require the requested range to be covered by every
  experiment, and allocating/in-place linear and spline helpers reject values
  outside the measured interval. Exact measured boundaries remain valid; no
  extrapolation policy is currently exposed.
- [ ] Give Savitzky-Golay derivative mode (`deriv > 0`) a distinct semantic
  contract from smoothing. It currently follows the generic smoothing metadata
  and quality-report path, which compares input signal with its derivative and
  can retain the source column's unit/nature. Define output dimensions using
  `delta` and the source X unit, distinguish derivative provenance/quality, and
  test a linear signal sampled in seconds and hours (including in-place use).
- [ ] Validate derivative accuracy on non-uniform time grids. The current
  centered secant `(y[i+1]-y[i-1])/(t[i+1]-t[i-1])` is not the exact derivative
  at `t[i]` for a curved signal on an irregular grid (for example `y=t^2` at
  `t=[0,1,3]`). Add an analytic quadratic test and decide/document the supported
  derivative scheme. Do not bridge large acquisition gaps as if they were
  ordinary local intervals; define a gap policy separately from normal edge
  null trimming.

### P1: method diagnostics and numerical robustness

- [ ] Audit Kissinger peak extraction for boundary maxima and flat/ambiguous
  plateaus. A maximum at the first/last conversion-grid point may be a truncated
  peak, not an observed `Tm`; currently it can enter the regression as a valid
  peak. Return per-experiment peak diagnostics and test clipped peaks and plateaus.
- [ ] Assess whether Kissinger should locate each peak on that experiment's own
  processed curve rather than a common conversion-interpolated grid. Compare
  `Tm` and resulting activation energy against an independent synthetic reference;
  this is scientific validation, not an assumed algorithm change.
- [ ] Reconcile Vyazovkin implementation and stated quadrature. The functional
  currently evaluates `exp(-E/(R*T_destination))*dt`, a right-endpoint sum,
  while module documentation describes a trapezoidal/exact integral. Confirm the
  intended published formulation, implement/document the matching quadrature,
  and compare against an independent reference while refining the conversion
  grid. Do not infer the direction or size of energy bias without this study.
- [ ] Report a Vyazovkin search minimum at `e_min`/`e_max` as boundary-limited,
  with the search step and objective value. Do not expose a default zero-valued
  regression object as if it were a fitted regression for this method.
- [ ] Replace silent/skipped invalid observations with explicit per-layer
  diagnostics where a method intentionally continues. Results should identify
  experiment IDs, conversion layer, accepted/rejected counts, and reason; a
  failed layer must not look like a complete smooth energy profile.
- [ ] Add stability diagnostics for isoconversional regressions: number of
  experiments used, `1/T` span, slope/activation-energy uncertainty where
  meaningful, and sensitivity to leaving out one experiment. A high R2 from two
  nearly identical temperatures is not evidence of a well-determined Ea.
- [ ] Clarify that `LinearRegressionResult::stderr` is residual standard error,
  not uncertainty of slope or activation energy; provide a separate statistic if
  the latter is reported.

### P1: filtering diagnostics and signal fidelity

- [ ] Make filter-quality reports metric-wise and diagnostic. A zero/undefined
  roughness denominator should not discard otherwise valid RMSE/correlation, and
  callers must retain the reason a metric is unavailable instead of collapsing
  the whole report to `None` with `.ok()`.
- [ ] Separate 'change relative to input' from 'accuracy relative to known
  signal.' Index-based roughness ratios are not time-aware and do not establish
  that a curve is ready for differentiation. Add TGA-oriented diagnostics on
  time-based derivative noise over a declared quiet region and mass-change
  consistency (integrated cleaned rate versus observed mass change).
- [ ] Validate smoothing using clean synthetic `m(t)` and `m'(t)` references:
  residual derivative noise, derivative RMSE, peak height/location where
  applicable, and integrated mass change. Treat thresholds as method- and
  sampling-specific; do not require every metric to improve monotonically.
- [ ] Extend physical-fidelity tests to spline/resampling and all remaining
  production filters, including irregular sampling, acquisition gaps, plateaus,
  boundary behavior, and time-unit changes.

### P2: errors, complexity, and performance measurements

- [x] Replace high-impact fitting/grid `InvalidOperation(String)` cases with
  typed errors for uncovered conversion ranges, insufficient observations,
  degenerate regression and backend non-convergence. Fit errors retain the
  experiment, X/Y column and model context; backend diagnostics are preserved
  verbatim. Fits at the minimum identifiable sample count emit a warning.
- [x] Remove the quadratic terminal-conversion-plateau validation in
  `ConversionGridBuilder::validate_input_data`. Terminal plateau membership is
  checked in one reverse pass; a 100,000-point plateau regression test protects
  acceptance and the unchanged threshold semantics.
- [ ] Reduce repeated full-frame collection in `TGADataset::column_as_array1`
  callers such as `filter_quality_report`: project/materialize the requested
  columns once and calculate metrics without building redundant full-frame and
  temporary `N x 2` arrays where practical.
- [ ] Benchmark representative 100-200 MB experiments and five-experiment
  series before broader memory redesign. Record wall time and peak RSS for
  filtering/quality reports, common-grid construction, long operation chains,
  and undo snapshots; retain the in-memory design unless measurements show a
  real bottleneck.

## Custom Fit Models

- [x] Add a custom-formula option to `Kinetic Methods -> Fit Model` without
  changing the built-in `FittingModelName` workflows.
- [x] Let users enter an expression, explicitly list fitted parameter names,
  and provide one finite initial guess per parameter. Use `Expr::try_parse_expression`
  for GUI input; never send an unchecked string through the panic-based parser.
- [x] Expose LM and Gavin as selectable backends for custom expressions. Keep
  built-in model backend defaults unchanged (exponential built-ins use VarPro;
  other built-ins use LM).
- [x] Support custom VarPro only through an explicit separable-model form:
  nonlinear parameter names/initial guesses plus named linear coefficients
  and one basis expression per coefficient. Do not imply that arbitrary
  formulas can be fitted by VarPro.
- [x] Validate formula variables against the independent variable and declared
  parameters, reject duplicate/empty parameter names and non-finite guesses,
  and report parser/backend errors through the existing typed domain/UI path.
- [x] Preserve custom model name, formula, selected solver, coefficients and
  R2 in fit results/provenance; keep fitted-column creation, plotting,
  evaluation previews and reconstruction sessions working for custom fits.
- [x] Add domain tests for custom LM/Gavin fits, explicit VarPro decomposition,
  accurate parameter recovery and reusable fitted-model evaluation. Add failure
  tests for malformed expressions, undeclared/missing variables, bad initial
  guesses, unsupported VarPro structure and backend errors.
- [x] Add egui_kittest coverage for custom-model controls, a successful fit
  creating/displaying the fitted column with coefficients and R2, and invalid
  formula feedback without a panic or dataset mutation.

## Formula Columns

- [x] Extend Column Manager formula columns from one input to multiple numeric
  inputs. Keep the existing one-variable workflow available and make the mode
  explicit in the same window.
- [x] Let users add/remove variable rows and bind each entered variable name to
  one source column in the selected experiment. Require an explicit output name;
  retain the existing output unit/nature controls and never replace or rebind
  existing columns implicitly.
- [x] Parse with `Expr::try_parse_expression`, compare the formula's variable set
  exactly against the declared names before constructing the RST lambdify
  closure, and report missing/unused/duplicate declarations instead of allowing
  a backend panic.
- [x] Materialize each distinct input column once, verify aligned lengths and
  numeric finite non-null inputs, evaluate rows fallibly, and publish the new
  column only after every result is finite. Preserve atomicity, undo, History,
  and all schema bindings on failure.
- [x] Record every source column and variable-to-column mapping in provenance
  and the operation description.
- [x] Add domain regression tests for multi-column evaluation, duplicate or
  invalid variable names, formula/declaration mismatch, missing/non-finite
  source values, non-finite results, provenance, undo, and no mutation on error.
- [x] Add egui_kittest coverage for entering multiple bindings and a formula,
  successful output creation, and a mismatched formula that produces a visible
  error without changing the experiment.
# Typed Document Metadata and Data Lineage

## Current Lineage Audit Status

The detailed checklist below was written before the latest implementation pass; use
this status summary where its checkbox state differs.

- [x] Stable row IDs are created for raw imports, typed single-dataset imports,
  synthetic data, simple IVP, network IVP, and fitting reconstruction. Restore paths
  validate saved identities; append and undo preserve the high-water mark.
- [x] Source lineage is recorded for measured, synthetic, simulated, and reconstructed
  rows. Mixed measured/simulated/reconstructed contributions in one dataset and mixed
  origins in one column now have a typed-series CSV round-trip regression test.
- [x] Append validates schema roles and units, remaps output row IDs, preserves origin
  references, and offsets operation references into merged history. Child datasets keep
  archived source history so copied operation IDs remain resolvable.
- [x] The reserved identity column is protected from user-facing column operations and
  excluded from public samples and ordinary exports. Typed-series CSV v10 validates row
  IDs, lineage, and history links atomically.
- [x] Simple and network IVP source metadata, including run conditions and coefficients,
  survives typed-series CSV save/open. Fitting reconstruction retains source links and
  marks only newly generated rows as reconstructed.
- [x] Preserve lazy data loading for a single-dataset typed CSV: parse only the small
  metadata header eagerly, scan the original file lazily, and materialize the row-ID
  projection needed to establish the high-water mark.
- [x] Treat standalone single-dataset typed CSV as an interchange export, consistent
  with the Save/Export contract: it writes public values and column metadata, but not
  row IDs, data lineage, or operation history. Import creates fresh measured lineage;
  full-fidelity document Save uses typed-series CSV.
- [x] Complete the mixed-origin acceptance path through sort, cut, Undo, selected-column
  export, and reopen. The regression checks row IDs, lineage sources, and the actual
  time/mass values before and after the round-trip.
- [x] Add a reproducible Criterion baseline for sort/filter/trim/full typed-series save
  with empty and populated lineage. A 2.5-million-row, 109 MiB CSV fixture measured on
  2026-12-02, Ryzen 9 9900X / 64 GiB / Windows 11, optimized bench profile without LTO:
  sort 447/443 ms, filter 204/352 ms, edge trim 410/676 ms, typed-series save
  1.266/1.363 s (empty/populated lineage). Peak process working set was 288.4 MiB.
  These are machine-specific baselines, not performance guarantees.
- [ ] Repeat the baseline on a low-memory/low-end target and track regressions over time.

- [x] Move measurement metadata into the typed experiment document: measurement date,
  optional time, sample description, initial sample mass with an explicit `g`/`mg`
  unit, instrument name/asset number, operator, and existing thermal conditions.
  Acquisition fields are optional; legacy documents load with unknown values. Sample
  mass rejects non-finite/non-positive values and can be converted to grams.
- [x] Do not assign a single `Measured`/`Synthetic`/`Reconstructed` origin to a mixed
  dataset. Represent measured sources, generated IVP/synthetic contributions, and
  reconstructed contributions independently. Initial `DataLineage`/`DataContribution`
  types, transactional recording, undo, and full typed-CSV round-trip are in place;
  stable row identity and its propagation are implemented. Mixed-origin IVP and
  reconstruction integration is covered by save/open tests.
- [x] Add stable internal row identity alongside Polars rows. Sort, filter, cut, and
  trim preserve IDs of surviving physical rows; same-frame column transforms retain
  IDs; a separate dataset gets its own namespace; append remaps incoming IDs into the
  target namespace. The reserved ID column is excluded from schema, ordinary frame
  access, and CSV data columns.
- [x] Store dataset-level source references and scoped lineage in the typed document;
  retain `ColumnProvenance` for per-column operation chains. A lineage contribution
  identifies source snapshot, operation/parameters, output columns, and the affected
  rows. Catalog fields remain a rebuildable search projection only. Row-scope integrity
  follows stable IDs through row deletion, sorting, append, rename, and column deletion.
- [x] Make lineage edits transactional and undoable; row-removal operations update
  affected ranges before commit, and Undo restores frame, identities, and lineage.
- [x] Extend typed CSV to version 10 with acquisition, lineage, and stable row identity
  metadata. Older versions without row IDs receive fresh identities on load; ordinary
  CSV exports do not expose the internal ID column.
- [x] Test mixed measured + IVP + reconstructed contributions in one experiment and
  mixed-origin rows in one column. Coverage includes typed-series round-trip, row identity
  through sort/filter/cut/append, lineage clipping and Undo, typed metadata, and sample
  mass validation.

### Lineage kinetic-method outputs

Architecture contract: method-created result columns keep operation-level scientific
lineage in `ColumnProvenance`; `DataLineage` remains row/source contribution lineage and
must not invent a one-to-one row mapping for results derived from many experiments.
Cross-experiment inputs are identified by immutable experiment identity plus the source
column, with the display ID retained only as a historical label.

- [x] Preserve stable source identity, display-ID snapshot, method, model parameters,
  input columns, fit/conversion range, units, and result diagnostics when publishing a
  kinetic-method output column. Do not route fitted outputs through the generic
  `add_column_from_vec` provenance that labels them only as external numeric data.
  Method outputs now use operation-level `KineticMethod` provenance; it intentionally
  does not invent row-to-row `DataLineage` for resampled or multi-source results.
- [x] For Sublimation fitted-rate columns, record the temperature/input columns and
  units, fitted `Ea`/`k0` model, conversion interval, diagnostics, and stable source
  identity; resolve the destination by identity, not mutable display ID. Multi-result
  publication commits atomically.
- [x] For isoconversional `Ea(eta)` result datasets, record the method, output grid
  range/count, all source experiment identities, active source columns/units, and
  conditions. Do not represent an `Ea(eta)` point as if it came from one source row.
- [x] Regression coverage includes source rename/ID reuse, input-column rename,
  multi-experiment isoconversional lineage, typed-series CSV round-trip, and failed
  publication leaving the series unchanged.

### Ревизия History, ColumnProvenance и DataLineage

Контракт: пара `(namespace, row_id: u64)` идентифицирует строку frame, а не физическое
измерение во всех её колонках. Например, значение на новой сетке LSQ в той же строке
не становится измеренным в момент исходного отсчёта. `History` отвечает на вопрос
«какую операцию выполнили», `ColumnProvenance` хранит входы, оси, метод и параметры
расчёта, а `DataLineage` указывает происхождение данных для набора строк и колонок.
Не вводить отдельный граф происхождения для каждой ячейки. Undo восстанавливает
frame, схему и происхождение согласованно, оставляя в журнале факт отмены.

**Открытый архитектурный вопрос:** resampling строит новую сетку, где каждая точка
может зависеть от нескольких исходных измерений. Сейчас frame сохраняет общие row ID
и дополняет новые колонки null-ами для выравнивания; ColumnProvenance фиксирует метод,
но DataLineage не может точно описать произвольное подмножество выходных строк через
текущие непрерывные `RowIdRange`. Нельзя объявлять значения на новой сетке измеренными
только потому, что они занимают прежние frame-слоты. До добавления row-scoped lineage
для resampling нужно определить, означает ли lineage происхождение frame-строки или
значение конкретной колонки, и как ссылаться на несколько исходных диапазонов без
помесячного графа зависимостей. Пока lineage источника и `ColumnProvenance` не теряются;
точное происхождение вычисленных точек на новой сетке отдельно не утверждается.

- [x] **P1. Создание и восстановление frame.** Разделить создание идентичности для
  новой сетки и восстановление уже записанных ID с валидацией. Проверить typed CSV
  одиночного опыта, оба пути IVP и реконструкцию после fitting: новый опыт должен
  сохраняться сразу, без предварительной сортировки или другой операции.
- [x] **P1. Заполнение происхождения в рабочих сценариях.** Записывать источник при
  raw-импорте, генерации синтетики, решении IVP и реконструкции, а не только через
  явный вызов из теста. В реконструированном опыте сохранить ссылки исходных точек;
  помечать как восстановленные только добавленные значения соответствующих колонок.
- [x] **P1. Append и выделение дочернего опыта.** До изменения данных проверять
  совместимость ролей и единиц всех соединяемых колонок, не только времени, имён
  и типов Polars. Не склеивать g с mg без явного преобразования. Сохранить ссылки
  на оба источника и цепочки вычислений: одинаковые численные `operation_id` из
  разных журналов не должны указывать на чужую операцию, в том числе при копировании
  provenance в дочерний опыт с новым журналом. These cases have focused regression tests.
- [x] **P1. Не переиспользовать ID.** `DataLineage::next_row_id` хранит верхнюю
  границу; Undo сохраняет максимум до/после отката, а append выделяет ID от неё,
  включая случай удалённого хвоста. Поле сохраняется в JSON-метаданных typed CSV.
  Для независимых копий добавлен `fork_independent()` с новым namespace. Повреждённый
  счётчик при восстановлении и исчерпание `u64` проверяются отдельными тестами.
- [x] **P1. Защитить служебную колонку.** Зарезервировать её имя для публичных
  операций создания, переименования и удаления. Отсутствие ID в существующем frame
  не должно молча создавать новый namespace или очищать lineage до валидации/снимка
  Undo. Новую идентичность создают конструктор и явная миграция старого документа.
  Явная запись происхождения отклоняет частично отсутствующий диапазон; пересечение
  с живыми строками уместно при обрезке. Устранить двойное обновление lineage при
  rename/drop.
- [x] **P1. Контракт typed CSV.** Отличать миграцию старой версии от повреждения v10:
  проверить отсутствие, повтор и неполноту записей ROWIDS, null/дубликаты ID,
  namespace и диапазоны ссылок. Ошибка открытия оставляет текущий документ без
  изменений. При частичном экспорте проецировать lineage на выбранные опыты и
  колонки, а не отбрасывать целиком. Служебные ID не являются колонкой данных
  для обычного табличного экспорта.
- [x] **P2. Таблица samples.** Получать заголовки и значения из одной упорядоченной
  проекции публичных колонок. Не выводить служебный ID и не полагаться на порядок
  обхода карты. Проверить как Column Manager, так и диагностический просмотр.
- [x] **P2. Сохранить ленивость.** `ensure_row_identity()` теперь проверяет только
  схему и namespace, не сканируя все ID на каждом вызове; при пустом lineage
  `lineage_for_frame()` не материализует ID-колонку. Валидация уникальности остаётся
  на границах восстановления. Bulk row deletion uses one Polars `is_in` predicate;
  typed single-CSV import keeps scientific columns lazy and materializes only row IDs.
  Filtering stays lazy when there is no row lineage; with lineage it collects the
  filtered frame once and reuses that result for both row-range clipping and storage.
  Hampel replacement no longer scans IDs because it removes no rows. Both paths have
  alignment/round-trip regression tests.

**Критерии приёмки**

- [x] Raw, typed single, простой IVP, сетевой IVP и реконструкция: создать опыт,
  сразу Save/Open серии, сверить значения, ID, источники и цепочки колонок.
- [x] Один документ со смешанным происхождением: измеренные, рассчитанные и
  восстановленные значения. После sort → cut → Undo и экспорта выбранных колонок
  сверить каждую ожидаемую пару «значение/источник», а не только число строк.
- [x] Удаление хвоста → append; append → Undo → другой append; независимые ветви;
  переполнение ID; несовместимые g/mg; совпадающие локальные номера операций.
  Для отказов проверить неизменность frame, схемы, истории и lineage.
- [x] Повреждённые варианты v10 отклоняются без замены открытого документа;
  валидная старая версия мигрирует. В samples значения t/T/m остаются под своими
  заголовками независимо от порядка вставки метаданных.
- [x] Измерить sort/filter/trim/save для CSV 109 MiB с пустым и непустым lineage;
  результаты и конфигурация записаны выше. Фильтрация с lineage теперь использует
  один результат выполнения для frame и обновления provenance.
- [ ] Повторить измерение пиковых затрат на целевой слабой машине; локальный benchmark
  на рабочей машине не характеризует пользовательские устройства.

# Coefficient Catalogue: General Model

The catalogue is the canonical home for accepted parameter-estimation results, not a DecExp/Arrhenius-only feature. One calculation has one typed result record and any number of named coefficients. A record may refer to one experiment or a series of experiments; a single experiment may have multiple independent fits, stages, or alternative processing branches.

- [x] Represent every coefficient with its symbol, optional typed role/stage, value, and unit; preserve unknown/custom roles visibly.
- [x] Store result-level provenance once: method/model/formula, solver/settings, axes/units, ranges, diagnostics, conditions, and stable source experiment IDs.
- [x] Support multi-coefficient results and multiple independent result records for one experiment/range family; never merge by matching coefficient names.
- [x] Clear pending analysis results and coefficient selections when the GUI replaces the active document.
- [x] Build generic grouped catalogue rows and a separate flat CSV export, with Arrhenius as an optional explicit consumer.
- [x] Persist the complete catalogue and lineage in typed-series CSV v7, including immutable experiment identities; round-trip and malformed-lineage atomicity are tested.
- [x] Cover representative multi-parameter, multi-source Combined, alternative-fit, generic TwoExp component, and Arrhenius workflows in domain/GUI tests.
- [x] Add typed records for Kissinger (Ea only) and Sublimation (Ea and k0), preserving source IDs, conditions/range, and diagnostics.
- [ ] Review future kinetic methods for new coefficient outputs and add typed adapters only when their semantics are established.

Isoconversional `Ea(alpha)` methods remain on their existing result-experiment pipeline and are outside this coefficient-catalogue work.

## Лабораторный каталог: библиотека, сервер и синхронизация

Это каталог лабораторных работ, а не замена TGADataset, Polars или typed CSV.
Локальный SQLite-каталог реализует карточки, публикации и внешние ссылки на
файлы. Клиентские операции не копируют и не меняют исходники. Обработка и обычное
сохранение KiThe работают без каталога и сети. Сервер, PostgreSQL и передача между
машинами отложены отдельным решением и в текущую локальную итерацию не входят.
GUI-план: [Catalog](../../gui/experimental_kinetics_gui/TODO.md#catalog-локальная-библиотека-и-сервер).

### Зафиксированные локальные архитектурные решения

- Typed KiThe-документ — источник истины для численных данных, binding, History,
  provenance, калибровочного снимка и каталога коэффициентов. SQLite хранит
  поисковую проекцию и каталожные аннотации; научные значения не редактируются
  независимо в двух местах.
- Поисковая карточка и снимок публикации должны соответствовать именно
  прикреплённому typed-документу. Если файл не соответствует текущему документу,
  не выдавать метаданные текущего окна за метаданные опубликованного файла.
- Локальный каталог уже проверяет typed-series identity и полный упорядоченный список
  Experiment identity в metadata-префиксе без чтения числовой части файла. Карточка и
  состав публикации сохраняются отдельным immutable JSON snapshot; legacy-публикации
  без него остаются читаемыми. Полное извлечение методов/численных условий из typed
  snapshot остаётся отдельной задачей GUI-проекции.
- Публикация фиксирует конкретный typed-документ/снимок и состав серии. Авторская
  интерпретация относится к публикации и её области анализа (опыт или серия);
  вычисленные результаты остаются типизированными результатами документа.
- Происхождение данных вычисляется из `DataLineage`, а не выбирается как единая
  характеристика смешанного опыта. Для краткого поискового фасета поддержать
  `Mixed`; старые/неполные документы могут иметь `Unknown`.
- Продолжение измерения остаётся операцией над typed dataset: порядок сегментов,
  временной сдвиг, выбранная цель замещения/создания фиксируются в History и
  lineage. Каталог связывает исходные файлы с публикацией и не дублирует логику
  склейки.
- Артефакт — неизменяемая запись о конкретной версии внешнего файла: UUID является
  идентичностью записи, SHA-256 — проверкой содержимого, а не глобальным ключом
  дедупликации. Один artifact ID может быть связан с несколькими публикациями;
  изменившееся содержимое регистрируется новой записью.
- Сырой файл прибора не обязан иметь `DataLineage`: это внешний источник, а не
  производная колонка. При его регистрации каталог хранит назначение `RawInstrumentData`,
  формат, путь и checksum; классификация происхождения карточки может оставаться `Unknown`
  до появления типизированного набора данных.
- Изображение и `.kplot` прикрепляются к публикации результата; `parent_publication_id`
  связывает её с исходной обработкой, когда она известна. Старые публикации и
  вложения не переписываются.
- Локальный этап рассчитан на одного активного редактора. Обновления атомарны, но
  защита от stale edits между параллельно открытыми процессами пока не обещается;
  revision/CAS-конфликты обязательны до многопользовательской синхронизации.
- Catalog UI/state принадлежит отдельному модулю GUI; `TestOptions` содержит только
  настройки корня библиотеки и будущего серверного профиля.

### Сущности и научная идентичность

- [x] Расширить карточку опыта датой ISO, тегами и явной классификацией
  измеренный/синтетический/реконструированный источник. GUI сохраняет и
  восстанавливает эти поля; повторная регистрация серии сохраняет метаданные
  остальных карточек. Дата проверяется до записи, старые JSON-карточки получают
  пустые date/tags по умолчанию.
- [x] Использовать существующую ExperimentMeta::identity для связи физического
  опыта с каталогом; переименование отображаемого id не создаёт новый опыт.
- [x] Текущая версия каталога хранит грубую классификацию источника в карточке;
  это поле не является авторитетной lineage и не должно трактоваться как описание
  всех строк смешанного документа.
- [x] Формировать coarse-классификацию происхождения из `DataLineage`, включая
  `Mixed`; фиксировать её в snapshot публикации, а не принимать как ручное утверждение
  о происхождении всех данных опыта. Для неизвестных legacy contributions сохранять
  `Unknown`.
- [x] Ввести постоянную идентичность серии, независимую от имени, пути документа
  и счётчиков data_revision/document_revision.
- [x] Представить состав серии отдельными связями с порядком: один опыт может
  участвовать в нескольких сериях без копирования карточки.
- [x] Ввести публикацию как неизменяемый снимок обработки опыта или серии:
  версия, автор, время, описание, исходная публикация, файлы и состав серии
  на момент публикации. Новая обработка создаёт новую публикацию, а не заменяет
  файлы, на которые ссылаются прежние графики и выводы. Snapshot поисковых карточек
  опытов/серий хранится внутри публикации и не меняется при последующей регистрации.
- [x] Авторская интерпретация хранится в `CatalogPublication.description` вместе
  с целью публикации (Experiment или Series); computed results остаются типизированными
  в typed document. Для `Ea(η)` target — Series, результат не копируется участникам.
  GUI явно подписывает поле как описание/интерпретацию публикации.

### Артефакты и источники истины

- [x] Представить файл отдельным артефактом: стабильный ID, назначение, формат,
  имя, размер, контрольная сумма, расположения и связи с публикациями.
  Одинаковый файл может использоваться несколькими публикациями.
- [x] Разделить назначение и формат. Поддержать пять пользовательских категорий:
  сырые файлы прибора; типизированные документы KiThe; беловики обработанных
  данных/результатов; изображения графиков; редактируемые .kplot.
- [x] К одной публикации опыта можно прикрепить несколько raw-файлов как отдельные
  артефакты; это покрыто тестом атомарной публикации двух файлов.
- [x] Сохранять lineage продолжения измерения в typed-series CSV: упорядоченные raw
  сегменты и их row ranges остаются раздельными, операция временного сдвига входит в
  History. Регрессия проверяет round-trip двух источников и диапазоны строк; GUI-тесты
  отдельно покрывают добавление объединённого опыта и явное замещение исходного.
  Каталог связывает raw-артефакты с публикацией и не выполняет склейку самостоятельно.
- [x] При открытии вложения `Typed KiThe document` различать typed dataset и
  typed series по сигнатуре содержимого: dataset открывает форму импорта отдельного
  опыта, series идёт через штатное Open/unsaved-changes подтверждение. Это не
  меняет классификацию беловиков CSV/TXT/XLSX как обменных артефактов.
- [x] Связывать новую публикацию PNG/JPEG/`.kplot` с выбранной родительской
  публикацией того же опыта/серии. Родитель необязателен; mismatch цели отклоняется
  до записи, исходная публикация и её вложения остаются неизменными.
- [x] Извлекать из прикреплённого typed-series CSV компактный научный summary
  публикации (AnalysisResultCatalog и kinetic-method provenance); не переписывать
  поисковые карточки и не переносить результат серии на отдельные опыты.

### Локальное и серверное хранение

### Проверка надёжности локального каталога

- [x] **P1. Проверять типизированный документ независимо от выбранного GUI purpose.**
  Прикрепление KiThe typed CSV как `Other` сейчас обходит проверку ID и состава:
  распознавать формат по содержимому до фиксации публикации и отклонять файл
  серии/опыта, не соответствующий цели. Purpose остаётся описанием назначения,
  а не переключателем защиты. Проверить GUI-default `Other`, ручной выбор purpose,
  неверный target и отсутствие частичных строк в SQLite. Ядро распознаёт тип
  по заголовку также при `Other`; regression проверяет отклонение чужого dataset ID.
- [x] **P1. Сверять заголовок и SHA-256 одной версии файла.** Сейчас заголовок typed
  CSV читается до отдельного прохода хеширования; замена файла между проходами
  может связать метаданные A с checksum B. Читать метаданные и считать хеш из
  одного открытого файла либо повторно проверять идентичность файла/метаданных
  перед commit. Typed-заголовок теперь разбирается с того же открытого file handle,
  с которого затем потоково вычисляется checksum; стабильность файла проверяется
  от исходного metadata snapshot до завершения хеширования. Parsing/target validation
  выполняются до транзакции. Все 36 store-тестов проходят.
- [x] **P1. Не пропускать проверку acquisition metadata молча.** Для typed-series
  CSV отсутствие записи `ACQ` при наличии даты/образца/прибора/оператора в карточке
  должно давать понятный отказ или явно типизированный режим legacy-документа;
  не приравнивать `не удалось сверить` к `совпало`. Dataset-only CSV содержит лишь
  ID и метаданные колонок: оставить его ограниченный контракт явным и проверить
  отдельным тестом. Missing `ACQ` теперь отклоняется, если в карточке есть хотя бы
  одно acquisition-поле; при пустой acquisition metadata omission допустим.
  Регрессия покрывает заполненную карточку и отсутствие `ACQ`.
- [x] **P1. Привязать запись к ожидаемой локальной библиотеке.** Фоновый worker
  повторно открывает путь после подготовки команды. Перед commit сверять
  сохранённый `library_id`, чтобы смена/пересоздание каталога по тому же пути
  не перенаправила публикацию. GUI worker фиксирует ID до spawn и сверяет его
  после повторного открытия SQLite, до операции записи. Store regression проверяет
  match/mismatch двух библиотек; worker mismatch уходит в обычный видимый error flow.
- [x] **P2. Явно подтверждать сокращение текущего состава серии.** Повторная
  регистрация старой копии с тем же series ID заменяет `series_members`, не удаляя
  карточки опытов и исторические публикации. До изменения отдавать GUI список
  исключаемых ID; без подтверждения состав остаётся прежним. Тест: 5 -> 3 опыта,
  тесты: сокращение 2 -> 1, отказ без изменения списка и применение после подтверждения;
  отдельные store-тесты закрепляют неизменность ранее созданных publication snapshots.
- [x] **P1. Не выдавать изменённое вложение за исторический документ.** Открытие
  артефакта публикации должно проверять SHA-256 по требованию, вне render loop;
  при mismatch запрещать открытие как опубликованной версии и отдельно позволять
  осознанно открыть текущий файл с диска. Проверить изменённый и отсутствующий
  файл, успешную проверку и сохранение workspace при отказе. GUI не предлагает Open/Import
  до успешного Verify; при mismatch отдельная явно названная команда открывает текущий
  файл с диска. egui_kittest покрывает typed series, dataset, raw и `.kplot`.

- [x] Закрепить тестом регистрацию первичного сырого файла
  до импорта/создания `TGADataset`: карточка опыта с `SourceKind::Unknown`, raw artifact,
  публикация и чтение из SQLite; никакая `DataLineage` не требуется и не синтезируется.
- [x] GUI-маршрут `Register raw source` создаёт самостоятельную карточку до импорта,
  помечает происхождение как `Unknown`, регистрирует только выбранные raw-файлы и не
  меняет открытую рабочую серию; lifecycle проверяется egui_kittest.
- [x] Typed CSV одиночного опыта несёт стабильный experiment identity, а
  публикация должна отклонять файл, ID которого не совпадает с карточкой. Сейчас в
  отличие от typed-series CSV одиночный dataset CSV не содержал этой идентичности.
  Полный и выборочный экспорт её записывают, оба пути импорта восстанавливают; каталог
  отвергает missing, malformed, duplicate и несовпадающий ID. Есть доменные и GUI-тесты.
- [x] `.kplot` открывается во встроенном KiThePlot Editor через `OpenProject`; при
  несохранённых правках есть отдельное подтверждение замены. PNG/JPEG открываются
  системным приложением, а ошибки открытия выводятся в статус GUI.
- [x] Проверить, что изменение/удаление внешнего файла не меняет запись публикации, а
  checksum verification надёжно различает missing/modified/verified; проверка больших
  файлов остаётся потоковой и вне UI render loop. Изменения отмечаются как Modified,
  отсутствующий файл как Missing; перепривязка не меняет публикации.
- [x] Перенос внешнего каталога поддержан явным `Relink moved folder`: фоновая операция
  проверяет каждый файл по размеру и SHA-256, сохраняет старую ссылку при несовпадении;
  покрыта доменным и egui_kittest маршрутами.
- [x] Повреждённая SQLite-БД даёт явную ошибку, а неизвестная schema version
  отвергается без переинициализации; обе регрессии проверены.
- [x] Символическая ссылка из выбранного root наружу отклоняется при relink на Unix;
  запись старого root остаётся неизменной. Проверка containment также действует при
  обычном разрешении пути.
- [x] Проверить повторное открытие SQLite после фиксации публикации и восстановление
  доступности внешнего файла после временного исчезновения его корня. Запись каталога
  сохраняется, а артефакт получает `Missing`, не подменяя путь и не удаляя данные.
- [ ] Перед релизом вручную проверить отключение/повторное подключение реального
  съёмного или сетевого тома и запуск приложения после аварийного завершения ОС;
  автоматические тесты закрывают чистое повторное открытие, missing-root и откат
  незавершённых транзакций, но не имитируют физическое отключение питания.
- [x] Добавить регрессии атомарности: ошибка чтения/хеширования любого вложения не должна
  оставлять частичную публикацию, карточку или orphan artifact; повтор после исправления
  должен завершаться штатно. Проверены и отказ инспекции набора файлов до транзакции, и
  откат записи после ошибки внутри публикации.
- [x] Сверить локальный каталог с GUI TODO и RU/EN Help: локальные сценарии регистрации,
  публикации, typed/raw открытия, проверки целостности и relink описаны; сервер,
  передача/синхронизация и агентные интеграции явно исключены из этого этапа.

- [x] Выделить самостоятельный доменный модуль `catalog/` вне численного ядра
  операций: типизированные карточки опыта/серии, публикации, артефакты и ID.
  Реализации операций хранилища и транспорта остаются отдельными этапами.
- [x] Добавить локальный SQLite store с транзакционным созданием схемы,
  foreign keys, busy timeout, проверкой schema version и хранением JSON payload
  рядом с индексируемыми ключами. Файл БД располагается только в выбранном
  пользователем корне библиотеки; данные экспериментов остаются вне БД.
- [x] Реализовать автономный локальный каталог без PostgreSQL: регистрировать
  серии и отдельные опыты, создавать локальные публикации, хранить внешние ссылки,
  metadata, size и SHA-256, разрешать ссылку в существующий локальный файл.
  Файлы остаются на месте; локальная очередь копирования/передачи не вводилась.
- [ ] На сервере использовать PostgreSQL для метаданных и отдельное файловое
  хранилище для артефактов. В первой реализации достаточно серверной папки.
- [ ] Доступ клиента и агентов выполнять через серверный API, не через прямые
  SQL-запросы из GUI. Подключение к PostgreSQL и серверные пути знает сервер.
- [x] Не хардкодить путь локальной библиотеки и БД. Путь задаётся пользователем
  через TGA Settings; серверные URL-профили хранятся отдельно, но сам серверный
  клиент пока отложен.
- [x] Хранить постоянный library_id независимо от расположения библиотеки.
  Перенос библиотеки на другой диск должен требовать только выбора нового пути.
- [x] Контракт артефакта хранит локальное расположение как root ID + относительный
  путь и серверное расположение как storage key. Store регистрирует canonical root
  при локальном вложении и разрешает ссылку с проверкой containment; физические
  файлы остаются вне каталога. Межмашинная серверная адресация отложена.
- [x] В локальной библиотеке хранить внешние файлы через именованный root ID и
  относительный путь с проверкой containment; физические файлы остаются снаружи.
  Межмашинная передача ID/checksum вместо локальных путей относится к отложенному
  серверному API. Не выдавать клиенту серверные учётные данные PostgreSQL.
- [x] Различать регистрацию внешней ссылки и копирование в управляемое хранилище.
  Не перемещать и не удалять оригиналы неявно. Регистрация ссылки не является
  резервным копированием. Политику управляемого локального копирования явно
  закрепить перед реализацией соответствующей команды.

### Публикация и обмен

### Принятый контракт: исследование, вещество и экспериментальная серия

- [x] Развести **исследование/кампанию** и **экспериментальную серию**. Исследование
  группирует родственные вещества и их серии для программы работ/сравнения; это
  организационный уровень, не вход кинетического метода.
- [x] Экспериментальная серия — набор опытов, предназначенный для совместной
  кинетической обработки: например, одно вещество при нескольких температурах или
  программах нагрева. Одна серия относится к одному веществу; серии по нескольким
  веществам не объединяются в один `TGASeries` только ради сравнения.
- [x] Различать химическое **вещество** и физический **образец/партию**. Исследование
  может включать несколько веществ; вещество может иметь несколько серий, включая
  отдельные изотермические и неизотермические наборы. Разные навески/образцы можно
  фиксировать на уровне опытов без превращения их в разные химические вещества.
- [x] Источник истины для состава, таблиц, колонок, binding, истории/provenance и
  результатов экспериментальной серии — её KiThe typed-series CSV. Каталог хранит
  идентичность/организацию исследования, связи исследования-вещества-серии, карточки,
  публикации и ссылки на файлы; он не дублирует frame и не переопределяет состав CSV.
- [x] Установить контракт публикаций: `Save` typed CSV и обновление карточки через
  Register не создают архивный снимок. Только явный `Publish snapshot` создаёт новую
  неизменяемую запись с текущим составом серии, метаданными, summary и вложениями.
  Добавление опыта в существующую серию с последующей публикацией создаёт новую
  публикацию той же серии; прежние публикации остаются историей.
- [x] Зафиксировать масштабирование истории: публикация всей серии после каждого из
  пяти добавлений даст пять снимков с составами 1, 2, 3, 4 и 5 опытов. Это явное
  действие пользователя, не автоматический эффект Save/Append. История группируется
  под серией и не должна смешиваться с карточками участников.
- [x] Зафиксировать предел текущей неизменяемости: публикация сохраняет метаданные,
  checksum и внешнюю ссылку, но не копирует байты файла. Поэтому прежняя публикация
  не гарантирует восстановление файла, если пользователь перезаписал его по тому же
  пути. Сохранение исторической версии требует отдельного versioned path или явно
  управляемой копии; Register/Publish не должны молча объявляться резервным копированием.
- [x] Расширить модель каталога сущностями `Study/Campaign`, `Substance/Material`
  и отдельными образцами/партиями; одна серия связана с одним веществом, а исследование
  может включать несколько веществ и независимых серий. Образец связывается с опытом;
  `TGASeries` не объединяет данные разных веществ.
- [x] Добавить проверяемый JSON manifest исследования: он фиксирует вещества,
  серии, текущий упорядоченный состав, связи опытов с образцами и ссылки на публикации.
  Численные данные и файлы не копируются. Store и GUI export покрыты round-trip тестом.
- [x] Зафиксировать предел локальной истории: publication сохраняет checksum и
  внешнюю ссылку, но не восстанавливает байты после перезаписи исходного файла.
  GUI предупреждает о том же пути с другим checksum. Versioned paths или managed
  copies не входят в выбранный локальный контракт и потребуют отдельного решения.
- [x] В Browse показывать последнюю публикацию первой; предыдущие snapshots доступны
  через отдельный переключатель истории. Публикации упорядочены по времени и не
  удаляются автоматически.
- [x] Добавить фильтрацию Browse по Study и Substance с сохранением раздельных
  серий и образцов. Фильтры Series/Experiment, метода, происхождения и тегов также доступны.

- [x] Зафиксировать версионированный transport-neutral wire contract для карточек,
  immutable publication и файлов без локальных путей. `CatalogRemoteClient` включает
  capabilities, поиск карточек/публикаций с cursor, manifest, chunked upload,
  resume offsets, commit/abort и chunked download.
- [x] Расширить `VirtualCatalogServer` до явного writable test endpoint. Пакет содержит
  snapshot карточек, публикацию и manifest файлов; размер/имя/SHA проверяются, retry
  с тем же publication ID идемпотентен, конфликт не перезаписывает существующие записи.
  Публикация видна только после полного checksum-verified commit. SQLite не затрагивается.
- [x] Передавать файлы клиентом в фоне потоково, чанками по 1 MiB. Повтор с тем же
  publication ID получает принятый offset; переданный manifest не содержит локальных
  путей, а карточки должны совпадать с immutable publication snapshot.
- [x] Принимать пакет в новую staging-папку, проверять размер и SHA каждого файла,
  сохранять `catalog-transfer.json` с карточками/публикацией и публиковать папку только
  после полной проверки. Существующие файлы не перезаписываются.
- [x] Виртуальная реализация доступна только из явно подписанного GUI Transfers;
  она не подменяет production backend и не может выглядеть как настоящая сеть.
- [ ] Реальный HTTP transport, аутентификация, серверные права и согласование
  PostgreSQL/file store появятся после доступности backend. Автоматический обмен не
  включать до проверки ручных операций на реальном сервере.
- [ ] Durable upload queue и продолжение после перезапуска клиента/сервера остаются
  следующим этапом; resume offsets текущего прототипа живут в памяти endpoint.
- [ ] Разделить состояния метаданных и файлов. Разрешить явную публикацию только
  карточки; удалённый пользователь видит, какие файлы ещё не загружены.
- [ ] Публиковать весь согласованный снимок серии без повторной отправки одного
  series CSV для каждого включённого опыта. Не отправлять уже принятые файлы повторно.
- [x] В прототипе считать контрольные суммы и передавать файлы в фоне потоково,
  чанками по 1 MiB; GUI не загружает весь файл в память и не блокирует кадр.
- [x] Виртуальный endpoint держит staged bytes отдельно до commit; неполный или
  checksum-invalid файл не виден как принятый артефакт.
- [ ] Для реального endpoint сохранять очередь после перезапуска и делать повтор
  идемпотентным; прототип проверяет retry/resume только в живом процессе.
- [x] При скачивании проверять целостность до публикации локального пакета; новая
  папка не заменяет typed document или исходники, существующее имя отклоняется.
- [ ] Хранить обе независимые обработки одного опыта. Конфликт редактирования
  карточки обнаруживать по версии, не применять молча last-write-wins.
- [ ] Разделить удаление скачанной копии, удаление из рабочего пространства и
  серверное удаление. Delete All в GUI не должен удалять архив на сервере.
- [ ] Отсутствующий/изменённый внешний файл не удаляет карточку: возвращать
  содержательную диагностику недоступности или несовпадения контрольной суммы.
- [ ] Типизировать ошибки конфигурации, доступа, отсутствия файла, сети, конфликта
  версий, несовместимой версии схемы и целостности; сохранять причины и контекст.
  Определить аутентификацию, права чтения/публикации/удаления и защищённое хранение
  клиентских секретов до включения удалённой записи.

### Машиночитаемость и агентные системы

- [ ] Зафиксировать версионированное JSON-представление карточек и публикаций:
  ID, тип источника, условия и единицы, состав серии, методы, ссылки и доступность.
- [ ] Основные поля и связи хранить реляционно, дополнительные метаданные прибора
  и метода в структурированном jsonb с документированным контрактом.
- [ ] Поддержать числовой/структурный поиск по условиям и методам независимо от
  текстового сходства; эмбеддинги не заменяют проверки температуры и единиц.
- [ ] Предусмотреть постраничное чтение и устойчивый курсор изменений для клиентов
  и поисковых индексов, без перечитывания всех карточек и файлов измерений.
- [ ] Эмбеддинги описаний и выводов оставить перестраиваемым производным индексом
  с указанием модели/версии источника. Агент по умолчанию имеет только чтение.

### Этапы и приёмочные проверки

- [x] Локальный этап: идентичности и модель публикаций/артефактов, SQLite,
  миграция схемы, настраиваемые корни и внешние файлы для серии и отдельного опыта.
- [ ] Этап 2: серверный API, PostgreSQL и файловое хранилище, явная публикация
  выбранных файлов и выборочное скачивание на другую машину.
- [x] Этап 3, часть GUI: маршрут Transfers доступен из каталога; виртуальный клиент
  отправляет snapshot и файлы, ищет публикации и принимает проверенный пакет в новую
  папку. Подробные проверки находятся в GUI TODO.
- [ ] Этап 3, открытие принятого пакета: связать его manifest/вложения со штатным
  typed loader, raw binding и KiThePlot без автоматического изменения рабочей серии.
- [ ] Этап 4: инкрементальная синхронизация, разрешение конфликтов и агентный поиск;
  автоматическую двустороннюю синхронизацию не включать до проверки ручных операций.
- [ ] Проверить rename, участие опыта в двух сериях, независимые обработки,
  сохранение старого состава серии, происхождение реконструкции и typed round-trip.
- [x] Проверить создание/повторное открытие SQLite-библиотеки, round-trip карточки
  и публикации, откат публикации при отсутствующем артефакте и отказ от размера
  файла вне диапазона SQLite integer.
- [x] Проверить перенос библиотеки вместе с вложениями и безопасное перепривязывание
  локальных корней. `Relink moved folder` проверяет наличие, containment, размер и
  checksum каждого вложения до транзакционного обновления root; при несовпадении
  ни одна ссылка не меняется. Покрыто доменными и egui_kittest-тестами.
- [ ] Главный gate: оборвать передачу серии, перезапустить и повторить запрос;
  получить ровно одну публикацию с целыми файлами. Проверить ошибку checksum,
  отказ БД после загрузки файла и отказ файлового хранилища до завершения публикации.
- [ ] Проверить одновременное изменение карточки, права доступа, работу offline,
  миграции локальной/серверной схемы и несовместимость версий API без порчи данных.
- [ ] Проверить нагрузку на серии порядка 1 ГБ: ограниченную память передачи,
  отзывчивость GUI, отсутствие повторного хеширования на каждом кадре/просмотре.
