#!/usr/bin/env python3
"""
Генератор Custom Content таблиц (*_mqc.tsv) для итогового отчёта MultiQC:
- Точность коллинга hap.py (SNV и INDEL: TP, FP, FN, Precision, Recall, F1)
- Сравнение BAM (DRAGMAP vs BWA-MEM vs GIAB)
- Профиль времени и пиковой памяти RSS по этапам
- Сводка Rust-эксперимента Trim Galore v2.6.0
"""

import argparse
import csv
from pathlib import Path
from typing import Dict, List


def write_happy_mqc(happy_dir: Path, out_file: Path) -> int:
    summaries = sorted(happy_dir.rglob("*.summary.csv")) if happy_dir.exists() else []
    rows: List[List[str]] = []
    for path in summaries:
        run_name = path.stem.replace(".summary", "")
        by_type: Dict[str, Dict[str, List[str]]] = {}
        with path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            for rec in reader:
                flt = rec.get("Filter", "")
                if flt not in ("PASS", "ALL"):
                    continue
                vtype = rec.get("Type", "")
                if vtype not in ("SNP", "INDEL"):
                    continue
                by_type.setdefault(vtype, {})[flt] = [
                    f"{run_name}_{vtype}",
                    run_name,
                    vtype,
                    rec.get("TRUTH.TP", "0"),
                    rec.get("TRUTH.FN", "0"),
                    rec.get("QUERY.FP", "0"),
                    rec.get("METRIC.Precision", "0"),
                    rec.get("METRIC.Recall", "0"),
                    rec.get("METRIC.F1_Score", "0"),
                ]
        for vtype in ("SNP", "INDEL"):
            chosen = by_type.get(vtype, {}).get("PASS") or by_type.get(vtype, {}).get("ALL")
            if chosen:
                rows.append(chosen)

    if not rows:
        return 0

    out_file.parent.mkdir(parents=True, exist_ok=True)
    with out_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("# id: 'hg001_happy_benchmark'\n")
        fh.write("# section_name: 'GIAB HG001 Benchmark (hap.py)'\n")
        fh.write("# description: 'Точность поиска SNV и INDEL относительно эталона GIAB v4.2.1'\n")
        fh.write("# plot_type: 'table'\n")
        fh.write("RowID\tRun\tType\tTP\tFN\tFP\tPrecision\tRecall\tF1\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return len(rows)


def wrap_tsv_as_mqc(src_tsv: Path, out_file: Path, mqc_id: str, section_name: str, desc: str) -> int:
    if not src_tsv.exists():
        return 0
    lines = [l for l in src_tsv.read_text(encoding="utf-8", errors="replace").splitlines() if l.strip()]
    if len(lines) < 2:
        return 0
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with out_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# id: '{mqc_id}'\n")
        fh.write(f"# section_name: '{section_name}'\n")
        fh.write(f"# description: '{desc}'\n")
        fh.write("# plot_type: 'table'\n")
        header = lines[0].split("\t")
        fh.write("RowID\t" + "\t".join(header) + "\n")
        for idx, line in enumerate(lines[1:], start=1):
            fh.write(f"row_{idx}\t{line}\n")
    return len(lines) - 1


def aggregate_resource_profile(profile_tsv: Path, out_file: Path) -> int:
    if not profile_tsv.exists():
        return 0
    by_stage: Dict[str, Dict[str, float]] = {}
    with profile_tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for rec in reader:
            st = rec.get("stage", "unknown")
            wall = float(rec.get("wall_sec", 0) or 0)
            rss = float(rec.get("peak_rss_mb", 0) or 0)
            entry = by_stage.setdefault(st, {"runs": 0.0, "total_wall_sec": 0.0, "max_peak_rss_mb": 0.0})
            entry["runs"] += 1
            entry["total_wall_sec"] += wall
            entry["max_peak_rss_mb"] = max(entry["max_peak_rss_mb"], rss)

    if not by_stage:
        return 0
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with out_file.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("# id: 'hg001_resource_profile'\n")
        fh.write("# section_name: 'Профиль времени и памяти (aldan 16CPU/128GB)'\n")
        fh.write("# description: 'Суммарное время и пиковый RSS (/usr/bin/time -v) по этапам пайплайна'\n")
        fh.write("# plot_type: 'table'\n")
        fh.write("Stage\tCommands_Count\tTotal_Wall_Sec\tTotal_Wall_Min\tMax_Peak_RSS_MiB\n")
        for st, d in sorted(by_stage.items()):
            fh.write(
                f"{st}\t{int(d['runs'])}\t{d['total_wall_sec']:.1f}\t"
                f"{d['total_wall_sec'] / 60.0:.2f}\t{d['max_peak_rss_mb']:.1f}\n"
            )
    return len(by_stage)


def main() -> int:
    parser = argparse.ArgumentParser(description="Сборка Custom Content таблиц для MultiQC")
    parser.add_argument("--results-dir", required=True, type=Path)
    parser.add_argument("--log-dir", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()

    n_happy = write_happy_mqc(args.results_dir / "benchmark", args.out_dir / "happy_accuracy_mqc.tsv")
    n_bam = wrap_tsv_as_mqc(
        args.results_dir / "benchmark" / "bam_comparison.tsv",
        args.out_dir / "bam_comparison_mqc.tsv",
        "hg001_bam_comparison",
        "Сравнение BAM: DRAGMAP vs BWA-MEM vs GIAB",
        "Сводка flagstat, MAPQ, insert size и глубины на общем участке",
    )
    n_res = aggregate_resource_profile(
        args.log_dir / "resource_profile.tsv",
        args.out_dir / "resource_profile_mqc.tsv",
    )
    print(f"[MULTIQC_CUSTOM] happy={n_happy}, bam={n_bam}, resources={n_res}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
