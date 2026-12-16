#!/usr/bin/env python3
"""
Проверка наличия, размера, опциональных MD5 и целостности gzip для всех
необходимых и опциональных файлов пайплайна HG001 (референсы, аннотации,
локальные инструменты и FASTQ-файлы).
"""

import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import sys
from collections import OrderedDict
from pathlib import Path
from typing import Dict, List, Optional, Tuple


MIN_REF_MB: Dict[str, float] = {
    "hs37d5_fa_gz": 750.0,
    "giab_truth_vcf": 50.0,
    "giab_truth_tbi": 0.1,
    "giab_truth_bed": 1.0,
    "dbsnp_vcf": 500.0,
    "dbsnp_idx": 0.01,
    "mills_indels": 10.0,
    "1000g_indels": 20.0,
    "ensembl_gtf": 10.0,
    "speedseq_ceph18_bed": 0.001,
    "speedseq_bin": 0.0001,
    "vawk_bin": 0.0001,
    "trimgalore_v260_tar": 0.0001,
    "trimgalore_v260_sha": 0.00001,
}


def parse_shell_env(path: Path, vars_ctx: Dict[str, str]) -> Dict[str, str]:
    """Читает простые пары KEY=VALUE из shell-конфигов с подстановкой $VAR и ${VAR}."""
    result = dict(vars_ctx)
    if not path.is_file():
        return result
    line_re = re.compile(r"^\s*(?:export\s+)?([A-Za-z_][A-Za-z0-9_]*)=(.*)$")
    var_re = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)(?::[^}]*)?\}|\$([A-Za-z_][A-Za-z0-9_]*)")
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            m = line_re.match(line)
            if not m:
                continue
            key, val = m.group(1), m.group(2).strip()
            if (len(val) >= 2) and ((val[0] == '"' and val[-1] == '"') or (val[0] == "'" and val[-1] == "'")):
                quote = val[0]
                val = val[1:-1]
            else:
                quote = ""
                if " #" in val:
                    val = val.split(" #", 1)[0].strip()
            if quote != "'":
                def _sub(match: re.Match) -> str:
                    vname = match.group(1) or match.group(2)
                    return result.get(vname, os.environ.get(vname, ""))
                val = var_re.sub(_sub, val)
            result[key] = val
    return result


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(4 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def check_gzip_file(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as gz:
            while gz.read(1024 * 1024):
                pass
        return True
    except Exception:
        return False


def format_size(size_bytes: int) -> str:
    if size_bytes <= 0:
        return "0 B"
    mb = size_bytes / (1024.0 * 1024.0)
    if mb >= 1024.0:
        return f"{mb / 1024.0:.2f} GB"
    if mb >= 0.1:
        return f"{mb:.1f} MB"
    kb = size_bytes / 1024.0
    if kb >= 1.0:
        return f"{kb:.1f} KB"
    return f"{size_bytes} B"


def is_exec_file(path: Path) -> bool:
    return path.is_file() and os.access(str(path), os.X_OK)


def locate_ref_file(
    root: Path,
    ref_id: str,
    relpath: str,
    shared_ref_dir: str,
) -> Tuple[Optional[Path], float, str]:
    """Возвращает (найденный_путь, min_mb, примечание)."""
    min_mb = MIN_REF_MB.get(ref_id, 0.0001)
    primary = root / relpath
    if primary.is_file():
        note = f"symlink->{os.path.realpath(primary)}" if primary.is_symlink() else ""
        return primary, min_mb, note

    if shared_ref_dir:
        shared_base = Path(shared_ref_dir)
        if shared_base.is_dir():
            for cand in (shared_base / relpath, shared_base / Path(relpath).name):
                if cand.is_file():
                    return cand, min_mb, "shared_ref_cache"

    if ref_id == "hs37d5_fa_gz":
        unpacked = root / "refs" / "hs37d5.fa"
        if unpacked.is_file():
            return unpacked, 2800.0, "unpacked hs37d5.fa"

    if ref_id in ("trimgalore_v260_tar", "trimgalore_v260_sha"):
        for installed in (root / "bin" / "trim_galore", root / "tools" / "trimgalore" / "trim_galore"):
            if is_exec_file(installed):
                return installed, 0.0001, "already_installed"

    if ref_id == "speedseq_bin":
        alt = root / "bin" / "speedseq"
        if alt.is_file():
            return alt, min_mb, "bin/speedseq"
    if ref_id == "vawk_bin":
        alt = root / "bin" / "vawk"
        if alt.is_file():
            return alt, min_mb, "bin/vawk"

    return None, min_mb, ""


def locate_fastq(root: Path, lib: str, fname: str, shared_fastq_dir: str) -> Tuple[Optional[Path], str]:
    cands = [
        (root / "data" / "raw" / lib / fname, ""),
        (root / "data" / "raw" / f"Sample_{lib}" / fname, f"Sample_{lib}"),
        (root / "data" / "raw" / fname, "data/raw"),
        (
            root / "data" / "raw" / "140127_D00360_0012_BH8GVUADXX" / "Project_RM8398" / f"Sample_{lib}" / fname,
            "Project_RM8398",
        ),
    ]
    if shared_fastq_dir:
        sdir = Path(shared_fastq_dir)
        if sdir.is_dir():
            cands.extend([
                (sdir / lib / fname, "shared_cache"),
                (sdir / f"Sample_{lib}" / fname, "shared_cache"),
                (sdir / fname, "shared_cache"),
            ])
    for cand, tag in cands:
        if cand.is_file():
            if not tag and cand.is_symlink():
                tag = "symlink"
            return cand, tag
    return None, ""


def check_references(root: Path, cfg: Dict[str, str], check_gzip: bool) -> List[Dict[str, str]]:
    manifest = root / cfg.get("REFERENCES_MANIFEST", "config/references_urls.tsv")
    shared_ref_dir = cfg.get("SHARED_REF_CACHE_DIR", "")
    rows_out: List[Dict[str, str]] = []

    if not manifest.is_file():
        return [{
            "category": "manifest",
            "id": "references_urls.tsv",
            "required": "REQUIRED",
            "status": "MISSING",
            "actual_bytes": "0",
            "actual_mb": "0.00",
            "expected_mb": "-",
            "path": str(manifest),
            "md5_status": "skip",
            "gzip_status": "skip",
            "note": "Манифест референсов не найден",
        }]

    with manifest.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            ref_id = r["id"].strip()
            cat = r["category"].strip()
            relpath = r["target_relpath"].strip()
            vtype = r["verify_type"].strip()
            is_req = r["required"].strip() == "1"
            req_label = "REQUIRED" if is_req else "OPTIONAL"

            found, min_mb, note = locate_ref_file(root, ref_id, relpath, shared_ref_dir)
            if found is None:
                status = "MISSING" if is_req else "OPT_MISSING"
                rows_out.append({
                    "category": cat,
                    "id": ref_id,
                    "required": req_label,
                    "status": status,
                    "actual_bytes": "0",
                    "actual_mb": "0.00",
                    "expected_mb": f">={min_mb:g}",
                    "path": str(root / relpath),
                    "md5_status": "skip",
                    "gzip_status": "skip",
                    "note": note or r["url"].strip(),
                })
                continue

            size_bytes = found.stat().st_size
            actual_mb = size_bytes / (1024.0 * 1024.0)
            gz_status = "skip"
            if size_bytes == 0:
                status = "EMPTY"
            elif actual_mb < min_mb:
                status = "TOO_SMALL"
            else:
                status = "OK"

            if status == "OK" and check_gzip and vtype == "gzip" and str(found).endswith(".gz"):
                if check_gzip_file(found):
                    gz_status = "OK"
                else:
                    gz_status = "FAIL"
                    status = "GZIP_FAIL"

            rows_out.append({
                "category": cat,
                "id": ref_id,
                "required": req_label,
                "status": status,
                "actual_bytes": str(size_bytes),
                "actual_mb": f"{actual_mb:.2f}",
                "expected_mb": f">={min_mb:g}",
                "path": str(found),
                "md5_status": "skip",
                "gzip_status": gz_status,
                "note": note,
            })

    giab_bam_rel = cfg.get("LOCAL_GIAB_CHR20_BAM", "refs/giab/giab.chr20_ctrl.bam").strip()
    if giab_bam_rel:
        giab_bam = root / giab_bam_rel
        if giab_bam.is_file():
            sz = giab_bam.stat().st_size
            amb = sz / (1024.0 * 1024.0)
            st = "EMPTY" if sz == 0 else ("TOO_SMALL" if amb < 1.0 else "OK")
            rows_out.append({
                "category": "control_bam",
                "id": "giab_chr20_ctrl_bam",
                "required": "OPTIONAL",
                "status": st,
                "actual_bytes": str(sz),
                "actual_mb": f"{amb:.2f}",
                "expected_mb": ">=1",
                "path": str(giab_bam),
                "md5_status": "skip",
                "gzip_status": "skip",
                "note": "опциональный локальный BAM chr20",
            })
        else:
            rows_out.append({
                "category": "control_bam",
                "id": "giab_chr20_ctrl_bam",
                "required": "OPTIONAL",
                "status": "OPT_MISSING",
                "actual_bytes": "0",
                "actual_mb": "0.00",
                "expected_mb": ">=1",
                "path": str(giab_bam),
                "md5_status": "skip",
                "gzip_status": "skip",
                "note": "этап 07 использует удалённый стриминг или пропуск",
            })

    return rows_out


def check_fastqs(
    root: Path,
    cfg: Dict[str, str],
    mode: str,
    size_tol: float,
    check_md5: bool,
    check_gzip: bool,
) -> Tuple[List[Dict[str, str]], Dict[str, Dict[str, float]]]:
    manifest = root / cfg.get("LIBRARIES_MANIFEST", "config/libraries_urls.tsv")
    shared_fq_dir = cfg.get("SHARED_RAW_FASTQ_DIR", "")
    p_lib = cfg.get("PILOT_LIBRARY", "U1a")
    p_lane = cfg.get("PILOT_LANE", "L001")
    p_part = cfg.get("PILOT_PART", "001")

    rows_out: List[Dict[str, str]] = []
    lib_stats: "OrderedDict[str, Dict[str, float]]" = OrderedDict()

    if not manifest.is_file():
        return ([{
            "category": "manifest",
            "id": "libraries_urls.tsv",
            "required": "REQUIRED",
            "status": "MISSING",
            "actual_bytes": "0",
            "actual_mb": "0.00",
            "expected_mb": "-",
            "path": str(manifest),
            "md5_status": "skip",
            "gzip_status": "skip",
            "note": "Манифест FASTQ не найден",
        }], lib_stats)

    with manifest.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            lib = r["library"].strip()
            lane = r["lane"].strip()
            part = r["part"].strip()
            fname = r["filename"].strip()
            exp_md5 = r["md5"].strip()
            exp_mb = float(r["size_mb"].strip())
            enabled = r["enabled"].strip() == "1"

            if mode == "pilot":
                if not (lib == p_lib and lane == p_lane and part == p_part):
                    continue
                is_req = True
            elif mode == "active":
                if not enabled:
                    continue
                is_req = True
            else:
                is_req = enabled

            req_label = "REQUIRED" if is_req else "OPTIONAL"
            if lib not in lib_stats:
                lib_stats[lib] = {
                    "total": 0,
                    "found": 0,
                    "ok": 0,
                    "problems": 0,
                    "actual_mb": 0.0,
                    "expected_mb": 0.0,
                    "required": 1 if is_req else 0,
                }
            lib_stats[lib]["total"] += 1
            lib_stats[lib]["expected_mb"] += exp_mb

            found, note = locate_fastq(root, lib, fname, shared_fq_dir)
            if found is None:
                status = "MISSING" if is_req else "OPT_MISSING"
                if is_req:
                    lib_stats[lib]["problems"] += 1
                rows_out.append({
                    "category": f"fastq:{lib}",
                    "id": fname,
                    "required": req_label,
                    "status": status,
                    "actual_bytes": "0",
                    "actual_mb": "0.00",
                    "expected_mb": f"{exp_mb:.1f}",
                    "path": str(root / "data" / "raw" / lib / fname),
                    "md5_status": "skip",
                    "gzip_status": "skip",
                    "note": r["url"].strip(),
                })
                continue

            sz = found.stat().st_size
            actual_mb = sz / (1024.0 * 1024.0)
            lib_stats[lib]["found"] += 1
            lib_stats[lib]["actual_mb"] += actual_mb

            tol_mb = max(2.0, exp_mb * size_tol)
            md5_status = "skip"
            gz_status = "skip"
            notes = [note] if note else []

            if sz == 0:
                status = "EMPTY"
            elif abs(actual_mb - exp_mb) > tol_mb:
                status = "SIZE_MISMATCH"
                notes.append(f"ожидалось ~{exp_mb:.1f} MB (±{tol_mb:.1f} MB)")
            else:
                status = "OK"

            if status == "OK" and check_md5:
                got_md5 = md5_file(found)
                if got_md5 == exp_md5:
                    md5_status = "OK"
                else:
                    md5_status = "FAIL"
                    status = "MD5_FAIL"
                    notes.append(f"md5 {got_md5[:10]}.. != {exp_md5[:10]}..")

            if status == "OK" and check_gzip:
                if check_gzip_file(found):
                    gz_status = "OK"
                else:
                    gz_status = "FAIL"
                    status = "GZIP_FAIL"
                    notes.append("повреждён gzip")

            if status == "OK":
                lib_stats[lib]["ok"] += 1
            elif is_req:
                lib_stats[lib]["problems"] += 1

            rows_out.append({
                "category": f"fastq:{lib}",
                "id": fname,
                "required": req_label,
                "status": status,
                "actual_bytes": str(sz),
                "actual_mb": f"{actual_mb:.2f}",
                "expected_mb": f"{exp_mb:.1f}",
                "path": str(found),
                "md5_status": md5_status,
                "gzip_status": gz_status,
                "note": "; ".join(notes),
            })

    return rows_out, lib_stats


def write_tsv(tsv_path: Path, all_rows: List[Dict[str, str]]) -> None:
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "category", "id", "required", "status", "actual_bytes",
        "actual_mb", "expected_mb", "path", "md5_status", "gzip_status", "note",
    ]
    tmp = tsv_path.with_suffix(tsv_path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in all_rows:
            w.writerow(r)
    os.replace(tmp, tsv_path)


def print_report(
    root: Path,
    mode: str,
    ref_rows: List[Dict[str, str]],
    fq_rows: List[Dict[str, str]],
    lib_stats: Dict[str, Dict[str, float]],
    tsv_path: Path,
    quiet: bool,
) -> int:
    print(f"=== ПРОВЕРКА ФАЙЛОВ ПАЙПЛАЙНА HG001 (режим: {mode}) ===")
    print(f"Корень: {root}")

    if not quiet:
        print("\n[1] Референсы, базы аннотаций и локальные инструменты:")
        print(f"  {'ID':<22} {'ТИП':<9} {'СТАТУС':<13} {'ФАКТ':>10} {'ОЖИДАЕТСЯ':>11}  {'ПРИМЕЧАНИЕ'}")
        print("  " + "-" * 86)
        for r in ref_rows:
            sz_str = format_size(int(r["actual_bytes"])) if r["actual_bytes"] != "0" else "-"
            exp_str = f"{r['expected_mb']} MB" if r["expected_mb"] != "-" else "-"
            note = r["note"]
            if len(note) > 65:
                note = note[:62] + "..."
            print(f"  {r['id']:<22} {r['required']:<9} {r['status']:<13} {sz_str:>10} {exp_str:>11}  {note}")

    print("\n[2] FASTQ по библиотекам:")
    print(f"  {'БИБЛ.':<6} {'ТИП':<9} {'НАЙДЕНО':>9} {'OK':>9} {'ПРОБЛЕМ':>8} {'ФАКТ_GB':>9} {'ПЛАН_GB':>9}")
    print("  " + "-" * 68)
    total_exp_mb = 0.0
    total_act_mb = 0.0
    for lib, st in lib_stats.items():
        req_lbl = "REQUIRED" if st["required"] else "OPTIONAL"
        print(
            f"  {lib:<6} {req_lbl:<9} {int(st['found']):>4}/{int(st['total']):<4} "
            f"{int(st['ok']):>4}/{int(st['total']):<4} {int(st['problems']):>8} "
            f"{st['actual_mb'] / 1024.0:>9.2f} {st['expected_mb'] / 1024.0:>9.2f}"
        )
        if st["required"] or mode == "all":
            total_exp_mb += st["expected_mb"]
            total_act_mb += st["actual_mb"]

    bad_fq = [r for r in fq_rows if r["status"] not in ("OK", "OPT_MISSING")]
    if bad_fq and (not quiet or len(bad_fq) <= 40):
        print(f"\n[3] Проблемные FASTQ-файлы ({len(bad_fq)}):")
        for r in bad_fq[:40]:
            sz_str = format_size(int(r["actual_bytes"])) if r["actual_bytes"] != "0" else "-"
            print(f"  - {r['id']} [{r['status']}] факт={sz_str}, план={r['expected_mb']} MB | {r['note']}")
        if len(bad_fq) > 40:
            print(f"  ... и ещё {len(bad_fq) - 40} (полный список в {tsv_path})")
    elif not quiet and fq_rows:
        print(f"\n[3] Детали FASTQ ({len(fq_rows)} файлов): проблем не обнаружено.")

    all_rows = ref_rows + fq_rows
    req_rows = [r for r in all_rows if r["required"] == "REQUIRED"]
    req_ok = [r for r in req_rows if r["status"] == "OK"]
    req_bad = [r for r in req_rows if r["status"] != "OK"]
    opt_bad = [r for r in all_rows if r["required"] == "OPTIONAL" and r["status"] not in ("OK", "OPT_MISSING")]

    free_gb = shutil.disk_usage(str(root)).free / (1024.0 ** 3)
    print("\n--- ИТОГО ---")
    print(f"Обязательные файлы : {len(req_ok)}/{len(req_rows)} OK, проблем: {len(req_bad)}")
    if opt_bad:
        print(f"Опциональные с ошибкой: {len(opt_bad)}")
    print(f"FASTQ объём (факт / план): {total_act_mb / 1024.0:.2f} GB / {total_exp_mb / 1024.0:.2f} GB")
    print(f"Свободно на диске        : {free_gb:.1f} GB")
    print(f"Подробный отчёт (TSV)    : {tsv_path}")

    return 0 if len(req_bad) == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Проверка наличия и размеров входных файлов пайплайна HG001")
    ap.add_argument("--root", default=str(Path(__file__).resolve().parent.parent), help="Корень пайплайна")
    grp = ap.add_mutually_exclusive_group()
    grp.add_argument("--pilot", action="store_true", help="Проверять только 2 пилотных FASTQ + референсы")
    grp.add_argument("--all", action="store_true", help="Проверять все 160 FASTQ (включая отключённые библиотеки)")
    ap.add_argument("--md5", action="store_true", help="Дополнительно проверять MD5 суммы имеющихся FASTQ")
    ap.add_argument("--gzip", action="store_true", help="Дополнительно проверять целостность .gz потоков")
    ap.add_argument("--size-tol", type=float, default=0.05, help="Допустимое отклонение размера FASTQ (по умолчанию 0.05 = 5%%)")
    ap.add_argument("--tsv", default="", help="Путь для сохранения TSV-отчёта")
    ap.add_argument("--quiet", action="store_true", help="Печатать только сводку и проблемные файлы")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    ctx = {"PIPELINE_ROOT": str(root), "HOME": os.environ.get("HOME", str(Path.home()))}
    cfg = parse_shell_env(root / "config" / "pipeline.env", ctx)
    cfg = parse_shell_env(root / "config" / "envs.conf", cfg)

    mode = "pilot" if args.pilot else ("all" if args.all else "active")
    default_log_dir = "logs_pilot" if args.pilot else "logs"
    tsv_path = Path(args.tsv) if args.tsv else (root / default_log_dir / "input_files_check.tsv")

    ref_rows = check_references(root, cfg, check_gzip=args.gzip)
    fq_rows, lib_stats = check_fastqs(
        root, cfg, mode=mode, size_tol=args.size_tol, check_md5=args.md5, check_gzip=args.gzip
    )
    write_tsv(tsv_path, ref_rows + fq_rows)
    return print_report(root, mode, ref_rows, fq_rows, lib_stats, tsv_path, quiet=args.quiet)


if __name__ == "__main__":
    raise SystemExit(main())
