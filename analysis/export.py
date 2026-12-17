"""Build a compact, allow-listed HG001 evidence set from the original report bundle."""
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


def rows(path, sep="\t"):
    with path.open(encoding="utf-8-sig", newline="") as src:
        yield from csv.DictReader(src, delimiter=sep)


def save(path, records):
    records = list(records)
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main(bundle, out):
    out.mkdir(exist_ok=True, parents=True)
    results = bundle / "results"
    qc = results / "qc"
    bam = qc / "bam/dragmap"
    mqc = results / "multiqc/multiqc_report_data"
    bench = results / "benchmark"
    for source in [results / "tuning/tuning_grid.tsv", results / "vcf/snpeff/annotation_counts.tsv",
                   bam / "HG001.markdup.coverage.tsv", bam / "HG001.bqsr.coverage.tsv",
                   mqc / "multiqc_fastqc.txt", mqc / "multiqc_trim_galore.txt",
                   mqc / "multiqc_picard_dups.txt", mqc / "multiqc_software_versions.txt",
                   mqc / "fastqc_per_base_sequence_quality_plot.txt"]:
        save(out / (source.stem + ".tsv"), rows(source))
    save(out / "seqkit.tsv", (dict(r, file=Path(r["file"]).name) for r in rows(qc / "raw/seqkit_raw_stats.tsv")))
    fastp = []
    for path in sorted((qc / "raw/fastp").glob("*.fastp.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        before = data["summary"]["before_filtering"]
        item = {"group": path.name.split(".")[0], **before}
        for mate in (1, 2):
            read = data[f"read{mate}_before_filtering"]
            for key in ["q20_bases", "q30_bases", "total_bases"]:
                item[f"r{mate}_{key}"] = read[key]
        item["after_reads"] = data["summary"]["after_filtering"]["total_reads"]
        fastp.append(item)
    save(out / "fastp.tsv", fastp)
    save(out / "bam.tsv", ({k: v for k, v in r.items() if k != "bam"} for r in rows(bench / "bam_comparison.tsv")))
    save(out / "differences.tsv", ({k: v for k, v in r.items() if k != "qname"} for r in rows(bench / "bam_read_diffs.tsv")))
    for name in ("HG001.markdup.flagstat.txt", "HG001.bqsr.flagstat.txt", "qualimap_markdup/genome_results.txt"):
        lines = (bam / name).read_text(encoding="utf-8").splitlines()
        # Qualimap's seven-angle-bracket titles look like Git conflict markers.
        clean = [l.replace(">>>>>>> ", "## ") for l in lines
                 if "/home/" not in l and l != ">>>>>>> Input"]
        (out / Path(name).name).write_text("\n".join(clean).rstrip() + "\n", encoding="utf-8", newline="\n")
    depths = Counter()
    with (bam / "plotCoverage_counts.tsv").open(encoding="utf-8") as src:
        for line in src:
            if not line.startswith("#"):
                depths[float(line.rstrip().split("\t")[-1])] += 1
    save(out / "depth_histogram.tsv", ({"depth": d, "positions": depths[d]} for d in sorted(depths)))
    covariates = defaultdict(lambda: [0, 0.0, 0.0])
    for r in rows(bam / "AnalyzeCovariates.csv", ","):
        n = int(r["Observations"])
        values = covariates[(r["EventType"], r["CovariateName"], r["Recalibration"])]
        values[0] += n
        values[1] += n * abs(float(r["Accuracy"]))
        values[2] += n * float(r["Accuracy"])
    save(out / "bqsr.tsv", (dict(event=e, covariate=c, phase=p, observations=n,
                                 weighted_mae=round(mae/n, 6), weighted_bias=round(bias/n, 6))
                             for (e, c, p), (n, mae, bias) in sorted(covariates.items())))
    save(out / "benchmarks.tsv", (dict(run=f.name.split(".")[0], **r)
         for f in sorted(bench.glob("*.summary.csv")) for r in rows(f, ",")))
    save(out / "strata.tsv", (dict(run=f.name.split(".")[0], **r)
         for f in sorted(bench.glob("happy_*_autosomes.extended.csv")) for r in rows(f, ",")))
    for f in sorted((results / "vcf").glob("*.bcftools_stats.txt")):
        lines = f.read_text(encoding="utf-8").splitlines()
        (out / f.name).write_text("\n".join(l for l in lines if l.startswith(("SN\t", "TSTV\t", "PSC\t", "DP\t", "IDD\t", "ST\t", "# SN", "# DP", "# PSC", "# TSTV", "# IDD", "# ST"))) + "\n", encoding="utf-8")
    effects = (results / "vcf/snpeff/HG001.snpeff.csv").read_text(encoding="utf-8").splitlines()
    (out / "snpeff.txt").write_text("\n".join(l.rstrip() for l in effects[:103] if "Command_line" not in l).rstrip() + "\n", encoding="utf-8", newline="\n")
    profile = []
    for r in rows(bundle / "logs/resource_profile.tsv"):
        command = r.pop("command")
        r["filter"] = command.split(" -i ")[1].split(" --threads")[0] if r["subtask"] == "filter_full_vcf" else ""
        profile.append(r)
    save(out / "resources.tsv", profile)
    log = (bundle / "logs/pipeline.log").read_text(encoding="utf-8")
    save(out / "disk.tsv", (dict(local_time=t, stage=stage, free_gb=gb)
         for t, stage, gb in re.findall(r"^\[([\d: -]+)\] \[ETA\].*?cur=([^: ]+).*?disk_free=([\d.]+)GB", log, re.M)))
    save(out / "entrypoints.tsv", ({key: r[key] for key in ("name", "env_key", "mode", "kind")}
         for r in rows(bundle / "logs/entrypoints_report.tsv")))
    milestones = ("VERIFY_MD5=", "Проверка парности", "уже построен", "AnalyzeCovariates PDF", "в нормализованном VCF")
    selected = [re.sub(r"/home/[^ ]+?/(refs/)", r"\1", line.rstrip())
                for line in log.splitlines() if any(token in line for token in milestones)]
    (out / "processing.txt").write_text("\n".join(selected) + "\n", encoding="utf-8", newline="\n")
    events = re.findall(r"^\[([\d: -]+)\].*?(СТАРТ ЭТАПА|ЗАВЕРШЁН ЭТАП|Пайплайн остановлен с кодом):? ([\w]+)(?: за (\d+)с)?", log, re.M)
    save(out / "timeline.tsv", (dict(local_time=t, action=a, stage_or_status=s, seconds=d) for t, a, s, d in events))
    save(out / "input_check.tsv", (dict(zip(["kind","id","requirement","status","bytes"],list(r.values())[:5]))
         for r in rows(bundle / "logs/input_files_check.tsv")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.bundle, args.output)
