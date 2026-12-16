#!/usr/bin/env python3
"""
Генератор сбалансированных BED-окон для аутосом 1-22 (SpeedSeq var / FreeBayes)
и контрольных/тюнинговых окон на chr20 (GIAB HG001 GRCh37).
"""

import argparse
from pathlib import Path
from typing import Dict, List, Tuple


AUTOSOMES = [str(i) for i in range(1, 23)]


def read_fai(fai_path: Path) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    with fai_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2:
                lengths[parts[0]] = int(parts[1])
    return lengths


def read_bed3(bed_path: Path) -> List[Tuple[str, int, int]]:
    intervals: List[Tuple[str, int, int]] = []
    with bed_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("track") or s.startswith("browser"):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                parts = s.split()
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            if end > start:
                intervals.append((chrom, start, end))
    return merge_intervals(intervals)


def merge_intervals(intervals: List[Tuple[str, int, int]]) -> List[Tuple[str, int, int]]:
    by_chr: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in intervals:
        by_chr.setdefault(c, []).append((s, e))
    out: List[Tuple[str, int, int]] = []
    for c, spans in by_chr.items():
        spans.sort()
        cur_s, cur_e = spans[0]
        for s, e in spans[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                out.append((c, cur_s, cur_e))
                cur_s, cur_e = s, e
        out.append((c, cur_s, cur_e))
    return out


def intersect_intervals(
    a: List[Tuple[str, int, int]],
    b: List[Tuple[str, int, int]],
) -> List[Tuple[str, int, int]]:
    """Линейное пересечение двух списков BED3 интервалов."""
    b_by_chr: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in b:
        b_by_chr.setdefault(c, []).append((s, e))
    for c in b_by_chr:
        b_by_chr[c].sort()

    a_by_chr: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in a:
        a_by_chr.setdefault(c, []).append((s, e))

    res: List[Tuple[str, int, int]] = []
    for c, a_spans in a_by_chr.items():
        b_spans = b_by_chr.get(c, [])
        if not b_spans:
            continue
        a_spans.sort()
        i = j = 0
        while i < len(a_spans) and j < len(b_spans):
            as_, ae = a_spans[i]
            bs, be = b_spans[j]
            s = max(as_, bs)
            e = min(ae, be)
            if e > s:
                res.append((c, s, e))
            if ae < be:
                i += 1
            else:
                j += 1
    return res


def make_autosome_windows(
    lengths: Dict[str, int],
    window_size: int,
    include_bed: List[Tuple[str, int, int]] = None,
) -> List[Tuple[str, int, int]]:
    raw_windows: List[Tuple[str, int, int]] = []
    for c in AUTOSOMES:
        if c not in lengths:
            raise KeyError(f"Хромосома {c} отсутствует в .fai")
        clen = lengths[c]
        pos = 0
        while pos < clen:
            end = min(clen, pos + window_size)
            raw_windows.append((c, pos, end))
            pos = end

    if include_bed:
        # Оставляем нарезку по window_size, пересечённую с include_bed
        raw_windows = intersect_intervals(raw_windows, include_bed)
    return raw_windows


def parse_region_str(region: str) -> Tuple[str, int, int]:
    """Парсит 1-based '20:10000001-11000000' -> 0-based BED ('20', 10000000, 11000000)."""
    chrom, coords = region.split(":", 1)
    s_str, e_str = coords.replace(",", "").split("-", 1)
    start_0 = max(0, int(s_str) - 1)
    end_0 = int(e_str)
    if end_0 <= start_0:
        raise ValueError(f"Некорректный регион: {region}")
    return chrom, start_0, end_0


def pad_interval(iv: Tuple[str, int, int], pad_bp: int, chrom_len: int) -> Tuple[str, int, int]:
    c, s, e = iv
    return (c, max(0, s - pad_bp), min(chrom_len, e + pad_bp))


def write_bed(path: Path, intervals: List[Tuple[str, int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        for c, s, e in intervals:
            fh.write(f"{c}\t{s}\t{e}\n")


def main() -> int:
    parser = argparse.ArgumentParser(description="Генератор BED-окон для HG001")
    parser.add_argument("--fai", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--window-size", type=int, default=10_000_000)
    parser.add_argument("--include-bed", type=Path, default=None)
    parser.add_argument("--giab-bed", required=True, type=Path)
    parser.add_argument("--tune-win1", default="20:10000001-11000000")
    parser.add_argument("--tune-win2", default="20:15000001-16000000")
    parser.add_argument("--pad-bp", type=int, default=1000)
    args = parser.parse_args()

    lengths = read_fai(args.fai)
    include_iv = read_bed3(args.include_bed) if (args.include_bed and args.include_bed.exists()) else None
    giab_iv = read_bed3(args.giab_bed)

    # 1. Окна аутосом 1-22 (полные и по хромосомам)
    auto_wins = make_autosome_windows(lengths, args.window_size, include_iv)
    write_bed(args.out_dir / "autosomes_1_22.windows.bed", auto_wins)

    by_chr: Dict[str, List[Tuple[str, int, int]]] = {c: [] for c in AUTOSOMES}
    for iv in auto_wins:
        if iv[0] in by_chr:
            by_chr[iv[0]].append(iv)
    for c, ivs in by_chr.items():
        write_bed(args.out_dir / "by_chrom" / f"chr{c}.windows.bed", ivs)

    # 2. Тюнинговое окно W1 и контрольное W2 на chr20
    for idx, reg in [("w1", args.tune_win1), ("w2", args.tune_win2)]:
        iv = parse_region_str(reg)
        clen = lengths.get(iv[0], iv[2] + args.pad_bp)
        write_bed(args.out_dir / f"tune_{idx}.bed", [iv])
        write_bed(args.out_dir / f"tune_{idx}.padded.bed", [pad_interval(iv, args.pad_bp, clen)])
        eval_iv = intersect_intervals([iv], giab_iv)
        write_bed(args.out_dir / f"eval_{idx}.bed", eval_iv)

    print(
        f"[WINDOWS] Сгенерировано {len(auto_wins)} окон по аутосомам 1-22 "
        f"(include_bed={'yes' if include_iv else 'no'}) и окна W1/W2 chr20."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
