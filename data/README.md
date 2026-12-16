# Данные прогона и правила подсчёта

Сохранены сводные показатели из локального архива `hg001_report_bundle`. Извлечение не требует доступа к серверу. Если архив доступен локально, из корня репозитория таблицы можно пересобрать в новом каталоге и сравнить с сохранёнными.

```bash
python analysis/export.py ../hg001_report_bundle ../hg001-export
python analysis/verify.py
```

Первая команда читает исходный архив. Вторая проверяет именно каталог `data` этого репозитория. Готовые таблицы позволяют повторить расчёты без исходного архива.

|Что проверяем|Файлы здесь|Первичный источник|
|---|---|---|
|Наличие, размеры и количество чтений|[Входы](input_check.tsv), [SeqKit](seqkit.tsv)|logs/input_files_check.tsv и results/qc/raw/seqkit_raw_stats.tsv|
|Качество по группам|[fastp](fastp.tsv), [FastQC](multiqc_fastqc.tsv), [профили качества](fastqc_per_base_sequence_quality_plot.tsv)|8 JSON fastp и таблицы MultiQC|
|Обрезка и дубликаты|[Trim Galore](multiqc_trim_galore.tsv), [Picard](multiqc_picard_dups.tsv)|multiqc_report_data, по два конца на группу и отдельные строки ветки BWA|
|Покрытие и состав BAM|[Qualimap](genome_results.txt), [глубины](depth_histogram.tsv), [до](HG001.markdup.coverage.tsv), [после](HG001.bqsr.coverage.tsv)|genome_results.txt, агрегация plotCoverage_counts.tsv и таблицы samtools coverage|
|Первичные записи|[MarkDuplicates](HG001.markdup.flagstat.txt), [BQSR](HG001.bqsr.flagstat.txt)|Два отчёта samtools flagstat|
|Калибровка|[BQSR](bqsr.tsv)|AnalyzeCovariates.csv, взвешенные средние Accuracy и её модуля в пределах типа ошибки, фактора и этапа|
|Сравнение картирования|[Сводка](bam.tsv), [различия](differences.tsv)|bam_comparison.tsv без путей и bam_read_diffs.tsv без идентификаторов чтений|
|Пороги и эталон|[Сетка](tuning_grid.tsv), [27 сравнений](benchmarks.tsv), [подгруппы](strata.tsv)|tuning_grid.tsv, все summary.csv и два аутосомных extended.csv|
|Состав VCF|[Исходный](HG001.speedseq.norm.bcftools_stats.txt), [финальный](HG001.final.filtered.bcftools_stats.txt)|Выбранные секции bcftools stats, включая SN, TSTV, DP и PSC|
|Аннотация|[Наличие ANN](annotation_counts.tsv), [эффекты](snpeff.txt)|annotation_counts.tsv и начало HG001.snpeff.csv без командной строки|
|Ресурсы и версии|[Время](timeline.tsv), [профиль](resources.tsv), [версии](multiqc_software_versions.tsv)|События pipeline.log, выбранные поля resource_profile.tsv и отчёт MultiQC|

## Как воспроизвести выводы

- В fastp для Q30 делят сумму q30_bases на сумму total_bases. Для GC используют веса по числу оснований. Парные счётчики Trim Galore повторяются в обеих строках R1 и R2. Число пар суммируется один раз, срезанные основания складываются по обеим сторонам.
- Для целых аутосом средняя глубина равна сумме произведений длины и meandepth, делённой на суммарную длину. Охват вычисляется из covbases. В deepTools знаменатель — все выбранные позиции, включая нули. Оценки длин чтений MultiQC получены из распределений FastQC, округлены и взвешены по числу чтений.
- Базовый уровень — нормализованный VCF до дополнительного фильтра. Для финала используются строки PASS. Строки ALL сохраняют и LOW_CONF. Все числа ошибок в отчёте — различия соответствующих счётчиков, без утверждения о совпадении идентификаторов отдельных вариантов.
- В hap.py полнота равна TRUTH.TP / TRUTH.TOTAL. Точность равна QUERY.TP / (QUERY.TP + QUERY.FP). В summary числитель восстанавливается из QUERY.TOTAL за вычетом FP и UNK. В extended он доступен явно. F1 = 2PR / (P + R). В сетке обоим классам дан одинаковый вес. Малая погрешность последнего знака связана с округлением метрик.
- Для разбивки по длине выбраны строки PASS с Subset, Genotype и QQ равными звёздочке. Для сравнения с границами выбраны TS_boundary и TS_contained с общим Subtype. Суммировать перекрывающиеся разрезы таблицы нельзя.
- В профиле имеются два запуска фильтра. Последний использовал QUAL ≥ 1 и FORMAT/DP ≥ 4. Исходный профиль не содержит полного вывода ошибок нормализации или всех параметров запуска.

Не переносятся полные HTML, данные окружения hap.py, служебные пути и незадействованные в отчёте файлы. Таблицы содержат статистику одного публичного эталонного образца.
