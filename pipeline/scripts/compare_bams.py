#!/usr/bin/env python3
"""
Сравнение BAM-файлов (DRAGMAP vs BWA-MEM на одинаковых чтениях U1a+U1b
и DRAGMAP vs готовый GIAB RMNISTHS_30xdownsample.bam на окнах chr20).
"""

import argparse
import statistics
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def run_cmd(cmd: List[str]) -> str:
    res = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return res.stdout


def parse_flagstat(bam: Path, region: Optional[str] = None) -> Dict[str, float]:
    cmd = ["samtools", "view", "-b", str(bam)] if region else None
    if region:
        # samtools flagstat напрямую не принимает регион, фильтруем через view -u
        p1 = subprocess.Popen(["samtools", "view", "-u", str(bam), region], stdout=subprocess.PIPE)
        p2 = subprocess.Popen(["samtools", "flagstat", "-"], stdin=p1.stdout, stdout=subprocess.PIPE, text=True)
        assert p1.stdout is not None
        p1.stdout.close()
        out, _ = p2.communicate()
    else:
        out = run_cmd(["samtools", "flagstat", str(bam)])

    metrics: Dict[str, float] = {
        "total_reads": 0.0,
        "primary_reads": 0.0,
        "duplicates": 0.0,
        "mapped": 0.0,
        "mapped_pct": 0.0,
        "properly_paired": 0.0,
        "properly_paired_pct": 0.0,
    }
    for line in out.splitlines():
        parts = line.split()
        if not parts:
            continue
        if "in total" in line:
            metrics["total_reads"] = float(parts[0])
        elif "primary\n" in (line + "\n") or line.endswith("primary"):
            metrics["primary_reads"] = float(parts[0])
        elif "primary duplicates" in line or ("duplicates" in line and "primary" not in line and metrics["duplicates"] == 0.0):
            metrics["duplicates"] = float(parts[0])
        elif "primary mapped" in line or ("mapped (" in line and "mate" not in line and metrics["mapped"] == 0.0):
            metrics["mapped"] = float(parts[0])
            if "(" in line and "%" in line:
                pct = line.split("(")[1].split("%")[0].strip()
                try:
                    metrics["mapped_pct"] = float(pct)
                except ValueError:
                    pass
        elif "properly paired" in line:
            metrics["properly_paired"] = float(parts[0])
            if "(" in line and "%" in line:
                pct = line.split("(")[1].split("%")[0].strip()
                try:
                    metrics["properly_paired_pct"] = float(pct)
                except ValueError:
                    pass
    if metrics["primary_reads"] == 0.0:
        metrics["primary_reads"] = metrics["total_reads"]
    return metrics


def parse_samtools_stats(bam: Path, region: Optional[str] = None) -> Dict[str, float]:
    cmd = ["samtools", "stats", str(bam)]
    if region:
        cmd.append(region)
    out = run_cmd(cmd)
    sn: Dict[str, float] = {}
    mapq_counts: Dict[int, int] = {}
    for line in out.splitlines():
        if line.startswith("SN\t"):
            parts = line.split("\t")
            if len(parts) >= 3:
                key = parts[1].rstrip(":")
                try:
                    sn[key] = float(parts[2])
                except ValueError:
                    pass
        elif line.startswith("MAPQ\t"):
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    mapq_counts[int(parts[1])] = int(parts[2])
                except ValueError:
                    pass
    tot_mapq = sum(mapq_counts.values()) or 1
    ge30 = sum(c for q, c in mapq_counts.items() if q >= 30) / tot_mapq * 100.0
    ge60 = sum(c for q, c in mapq_counts.items() if q >= 60) / tot_mapq * 100.0
    return {
        "insert_size_avg": sn.get("insert size average", 0.0),
        "insert_size_sd": sn.get("insert size standard deviation", 0.0),
        "error_rate": sn.get("error rate", 0.0),
        "mapq_ge30_pct": ge30,
        "mapq_ge60_pct": ge60,
    }


def compute_region_depth(bam: Path, region: str) -> Dict[str, float]:
    """Глубина с учётом нулей (samtools depth -a) на указанном окне."""
    out = run_cmd(["samtools", "depth", "-a", "-r", region, str(bam)])
    depths: List[int] = []
    for line in out.splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            depths.append(int(parts[2]))
    if not depths:
        return {"mean_depth": 0.0, "median_depth": 0.0, "pct_ge10x": 0.0}
    ge10 = sum(1 for d in depths if d >= 10) / len(depths) * 100.0
    return {
        "mean_depth": sum(depths) / len(depths),
        "median_depth": float(statistics.median(depths)),
        "pct_ge10x": ge10,
    }


def collect_bam_row(label: str, bam: Path, depth_region: str, flagstat_region: Optional[str] = None) -> Dict[str, object]:
    fs = parse_flagstat(bam, flagstat_region)
    st = parse_samtools_stats(bam, flagstat_region)
    dp = compute_region_depth(bam, depth_region)
    dup_pct = (fs["duplicates"] / fs["primary_reads"] * 100.0) if fs["primary_reads"] > 0 else 0.0
    return {
        "label": label,
        "bam": str(bam),
        "region": flagstat_region or "ALL",
        "depth_region": depth_region,
        "primary_reads": int(fs["primary_reads"]),
        "mapped_pct": round(fs["mapped_pct"], 3),
        "properly_paired_pct": round(fs["properly_paired_pct"], 3),
        "duplicates_pct": round(dup_pct, 3),
        "mapq_ge30_pct": round(st["mapq_ge30_pct"], 3),
        "mapq_ge60_pct": round(st["mapq_ge60_pct"], 3),
        "insert_size_avg": round(st["insert_size_avg"], 2),
        "error_rate": round(st["error_rate"], 6),
        "mean_depth": round(dp["mean_depth"], 2),
        "median_depth": round(dp["median_depth"], 2),
        "pct_ge10x": round(dp["pct_ge10x"], 2),
    }


def compare_read_alignments(
    bam_a: Path,
    bam_b: Path,
    region: str,
    max_reads: int,
    out_tsv: Path,
) -> Dict[str, int]:
    """Поразбор различий координат, MAPQ и CIGAR для общих (qname, mate) в регионе."""
    def extract(bam: Path) -> Dict[Tuple[str, int], Tuple[str, str, str, str]]:
        # Исключаем secondary/supplementary (-F 2304)
        out = run_cmd(["samtools", "view", "-F", "2304", str(bam), region])
        rec: Dict[Tuple[str, int], Tuple[str, str, str, str]] = {}
        for i, line in enumerate(out.splitlines()):
            if i >= max_reads:
                break
            cols = line.split("\t", 6)
            if len(cols) < 6:
                continue
            qname, flag_s, rname, pos, mapq, cigar = cols[:6]
            flag = int(flag_s)
            mate = 1 if (flag & 64) else (2 if (flag & 128) else 0)
            rec[(qname, mate)] = (rname, pos, mapq, cigar)
        return rec

    a_map = extract(bam_a)
    b_map = extract(bam_b)
    common = sorted(set(a_map.keys()) & set(b_map.keys()))
    same_pos = 0
    same_cigar = 0
    diff_rows: List[str] = []

    for key in common:
        ra, pa, mqa, ca = a_map[key]
        rb, pb, mqb, cb = b_map[key]
        if ra == rb and pa == pb:
            same_pos += 1
        if ca == cb:
            same_cigar += 1
        if (ra, pa, ca) != (rb, pb, cb) and len(diff_rows) < 500:
            diff_rows.append(f"{key[0]}\tR{key[1]}\t{ra}:{pa}\t{mqa}\t{ca}\t{rb}:{pb}\t{mqb}\t{cb}")

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("qname\tmate\tdragmap_pos\tdragmap_mapq\tdragmap_cigar\tbwa_pos\tbwa_mapq\tbwa_cigar\n")
        for r in diff_rows:
            fh.write(r + "\n")

    return {"common_pairs": len(common), "same_pos": same_pos, "same_cigar": same_cigar}


def main() -> int:
    parser = argparse.ArgumentParser(description="Сравнение BAM-файлов DRAGMAP, BWA-MEM и GIAB")
    parser.add_argument("--dragmap-u1ab", required=True, type=Path)
    parser.add_argument("--bwa-u1ab", required=True, type=Path)
    parser.add_argument("--dragmap-full", type=Path, default=None)
    parser.add_argument("--giab-chr20", type=Path, default=None)
    parser.add_argument("--depth-region", default="20:10000001-11000000")
    parser.add_argument("--max-reads", type=int, default=200000)
    parser.add_argument("--out-summary", required=True, type=Path)
    parser.add_argument("--out-diffs", required=True, type=Path)
    args = parser.parse_args()

    rows = [
        collect_bam_row("DRAGMAP_U1ab_full", args.dragmap_u1ab, args.depth_region),
        collect_bam_row("BWA_MEM_U1ab_full", args.bwa_u1ab, args.depth_region),
    ]
    if args.dragmap_full and args.dragmap_full.exists():
        rows.append(collect_bam_row("DRAGMAP_8libs_full", args.dragmap_full, args.depth_region))
        rows.append(collect_bam_row("DRAGMAP_8libs_chr20_win1", args.dragmap_full, args.depth_region, args.depth_region))
    if args.giab_chr20 and args.giab_chr20.exists():
        rows.append(collect_bam_row("GIAB_RMNISTHS_chr20_win1", args.giab_chr20, args.depth_region, args.depth_region))

    cols = list(rows[0].keys())
    args.out_summary.parent.mkdir(parents=True, exist_ok=True)
    with args.out_summary.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    read_stats = compare_read_alignments(
        args.dragmap_u1ab, args.bwa_u1ab, args.depth_region, args.max_reads, args.out_diffs
    )
    print(
        f"[COMPARE_BAMS] Сводка -> {args.out_summary}; "
        f"общих чтений в {args.depth_region}: {read_stats['common_pairs']} "
        f"(совпала позиция={read_stats['same_pos']}, CIGAR={read_stats['same_cigar']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
