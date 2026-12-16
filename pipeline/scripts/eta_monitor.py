#!/usr/bin/env python3
"""
Параллельный фоновый монитор времени выполнения, ресурсов и динамического ETA
для NGS-пайплайна HG001 на сервере aldan (16 CPU, 128 GB RAM, лимит 24 ч).
Работает только на стандартной библиотеке Python 3.
"""

import argparse
import datetime
import json
import os
import shutil
import signal
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple


_STOP_REQUESTED = False


def _handle_signal(signum: int, frame: Any) -> None:
    global _STOP_REQUESTED
    _STOP_REQUESTED = True


def load_weights(weights_path: Path) -> Dict[str, Any]:
    with weights_path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_events(events_path: Path) -> List[Dict[str, Any]]:
    events: List[Dict[str, Any]] = []
    if not events_path.exists():
        return events
    with events_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                events.append(json.loads(line))
            except json.JSONDecodeError:
                continue
    return events


def read_checkpoints(checkpoints_dir: Path) -> Tuple[Set[str], Dict[str, List[Tuple[str, float]]]]:
    """Возвращает (множество завершённых этапов, словарь завершённых подзадач по этапам)."""
    done_stages: Set[str] = set()
    done_subtasks: Dict[str, List[Tuple[str, float]]] = {}
    if not checkpoints_dir.exists():
        return done_stages, done_subtasks

    for p in checkpoints_dir.glob("*.done"):
        try:
            content = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        kv: Dict[str, str] = {}
        for line in content.splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                kv[k.strip()] = v.strip()
        if kv.get("status") != "OK":
            continue
        stage = kv.get("stage", "")
        subtask = kv.get("subtask", "")
        dur = 0.0
        try:
            dur = float(kv.get("duration_sec", "0") or "0")
        except ValueError:
            dur = 0.0
        if stage and not subtask:
            done_stages.add(stage)
        elif stage and subtask:
            done_subtasks.setdefault(stage, []).append((subtask, dur))
    return done_stages, done_subtasks


def format_hms(seconds: float) -> str:
    sec = max(0, int(round(seconds)))
    h = sec // 3600
    m = (sec % 3600) // 60
    s = sec % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


def compute_eta(
    weights_cfg: Dict[str, Any],
    events: List[Dict[str, Any]],
    done_stages: Set[str],
    done_subtasks: Dict[str, List[Tuple[str, float]]],
    enabled_stages: Optional[Set[str]] = None,
    mode: str = "full",
    now_ts: Optional[float] = None,
    run_start_ts: Optional[float] = None,
    budget_hours: Optional[float] = None,
) -> Dict[str, Any]:
    """Вычисляет прогресс, калибровочный коэффициент скорости и оставшееся время (ETA)."""
    now = now_ts if now_ts is not None else time.time()
    cal = weights_cfg.get("calibration", {})
    ema_alpha = float(cal.get("ema_alpha", 0.45))
    min_ratio = float(cal.get("min_ratio", 0.25))
    max_ratio = float(cal.get("max_ratio", 4.0))
    budget_h = float(budget_hours if budget_hours is not None else weights_cfg.get("budget_hours", 24))

    stages_cfg: List[Dict[str, Any]] = weights_cfg.get("stages", [])
    if enabled_stages is not None:
        stages_cfg = [s for s in stages_cfg if s["id"] in enabled_stages]

    base_key = "base_sec_pilot" if mode == "pilot" else "base_sec_full"
    units_key = "expected_units_pilot" if mode == "pilot" else "expected_units_full"

    # Индексация событий по этапам
    stage_started: Dict[str, float] = {}
    stage_finished: Dict[str, Tuple[float, float]] = {}
    subtask_stats: Dict[str, Dict[str, Any]] = {}
    current_stage: Optional[str] = None
    current_subtask: str = ""
    first_event_ts: Optional[float] = None

    for ev in events:
        ts = float(ev.get("ts", now))
        if first_event_ts is None:
            first_event_ts = ts
        etype = ev.get("event", "")
        st = ev.get("stage", "")
        sub = ev.get("subtask", "")
        if etype == "pipeline_start":
            first_event_ts = ts
        elif etype == "stage_start" and st:
            stage_started[st] = ts
            current_stage = st
            current_subtask = sub
        elif etype == "subtask_start" and st:
            current_stage = st
            current_subtask = sub
        elif etype == "subtask_done" and st:
            info = subtask_stats.setdefault(st, {"durations": [], "units_done": 0, "units_total": 0})
            dur = float(ev.get("duration_sec", 0) or 0)
            if dur > 0:
                info["durations"].append(dur)
            info["units_done"] = max(info["units_done"], int(ev.get("units_done", 0) or 0))
            ut = int(ev.get("units_total", 0) or 0)
            if ut > 0:
                info["units_total"] = ut
        elif etype == "stage_done" and st:
            dur = float(ev.get("duration_sec", 0) or 0)
            if dur <= 0 and st in stage_started:
                dur = max(1.0, ts - stage_started[st])
            stage_finished[st] = (ts, dur)
            if current_stage == st:
                current_stage = None
                current_subtask = ""
        elif etype == "stage_skipped" and st:
            stage_finished[st] = (ts, 0.0)

    start_ts = run_start_ts if run_start_ts is not None else (first_event_ts if first_event_ts is not None else now)
    elapsed_sec = max(0.0, now - start_ts)

    # Калибровка скорости по завершённым масштабируемым этапам (EMA)
    speed_ratio = 1.0
    for s in stages_cfg:
        sid = s["id"]
        if not s.get("scalable", False):
            continue
        if sid in stage_finished and stage_finished[sid][1] > 0:
            expected = max(1.0, float(s.get(base_key, 60)))
            observed = stage_finished[sid][1]
            raw_r = max(min_ratio, min(max_ratio, observed / expected))
            speed_ratio = ema_alpha * raw_r + (1.0 - ema_alpha) * speed_ratio

    total_expected_base = sum(float(s.get(base_key, 0)) for s in stages_cfg)
    completed_base_weight = 0.0
    eta_sec = 0.0
    stage_rows: List[Dict[str, Any]] = []
    stages_done_count = 0

    for s in stages_cfg:
        sid = s["id"]
        base_sec = float(s.get(base_key, 60))
        exp_units = max(1, int(s.get(units_key, 1)))
        is_done = sid in done_stages or sid in stage_finished
        sub_list = done_subtasks.get(sid, [])
        ev_sub = subtask_stats.get(sid, {})

        if is_done:
            status = "DONE"
            stages_done_count += 1
            completed_base_weight += base_sec
            rem = 0.0
            actual_d = stage_finished[sid][1] if sid in stage_finished else sum(d for _, d in sub_list)
            unit_progress = f"{exp_units}/{exp_units}"
        elif current_stage == sid or (sid in stage_started and sid not in stage_finished) or len(sub_list) > 0:
            status = "RUNNING"
            st_elapsed = max(0.0, now - stage_started.get(sid, now))
            u_done = max(len(sub_list), int(ev_sub.get("units_done", 0)))
            u_total = max(exp_units, int(ev_sub.get("units_total", 0) or exp_units))
            durs = list(ev_sub.get("durations", []))
            if not durs and sub_list:
                durs = [d for _, d in sub_list if d > 0]

            if u_done > 0 and u_total > u_done and durs:
                avg_unit = sum(durs) / len(durs)
                rem = avg_unit * (u_total - u_done)
                frac = min(0.99, u_done / float(u_total))
            elif u_done > 0 and u_total > 0:
                frac = min(0.99, u_done / float(u_total))
                est_total = (base_sec * speed_ratio) if s.get("scalable", False) else base_sec
                rem = max(0.0, est_total * (1.0 - frac))
            else:
                est_total = (base_sec * speed_ratio) if s.get("scalable", False) else base_sec
                rem = max(0.0, est_total - st_elapsed)
                frac = min(0.95, st_elapsed / max(1.0, est_total))
            completed_base_weight += base_sec * frac
            eta_sec += rem
            actual_d = st_elapsed
            unit_progress = f"{u_done}/{u_total}"
        else:
            status = "PENDING"
            est_sec = (base_sec * speed_ratio) if s.get("scalable", False) else base_sec
            rem = est_sec
            eta_sec += rem
            actual_d = 0.0
            unit_progress = f"0/{exp_units}"

        stage_rows.append(
            {
                "id": sid,
                "label": s.get("label", sid),
                "status": status,
                "units": unit_progress,
                "elapsed_sec": actual_d,
                "eta_sec": rem,
                "peak_ram_gb_est": s.get("peak_ram_gb_est", 0),
            }
        )

    progress_pct = (
        min(100.0, (completed_base_weight / total_expected_base) * 100.0)
        if total_expected_base > 0
        else 100.0
    )
    total_projected_sec = elapsed_sec + eta_sec
    budget_sec = budget_h * 3600.0
    budget_warning = total_projected_sec > budget_sec
    finish_dt = datetime.datetime.fromtimestamp(now + eta_sec, tz=datetime.timezone.utc)

    return {
        "now_ts": now,
        "elapsed_sec": elapsed_sec,
        "eta_sec": eta_sec,
        "total_projected_sec": total_projected_sec,
        "budget_hours": budget_h,
        "budget_warning": budget_warning,
        "progress_pct": progress_pct,
        "speed_ratio": speed_ratio,
        "predicted_finish_utc": finish_dt.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "current_stage": current_stage or "-",
        "current_subtask": current_subtask or "-",
        "stages_done": stages_done_count,
        "stages_total": len(stages_cfg),
        "stages": stage_rows,
    }


def read_sys_metrics(work_dir: Path) -> Dict[str, Any]:
    metrics: Dict[str, Any] = {
        "load_1m": "n/a",
        "ram_used_gb": "n/a",
        "ram_total_gb": "n/a",
        "disk_free_gb": "n/a",
        "disk_total_gb": "n/a",
    }
    try:
        load1, _, _ = os.getloadavg()
        metrics["load_1m"] = f"{load1:.2f}"
    except (OSError, AttributeError):
        pass

    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        try:
            vals: Dict[str, int] = {}
            for line in meminfo.read_text(encoding="utf-8", errors="replace").splitlines():
                parts = line.split()
                if len(parts) >= 2:
                    vals[parts[0].rstrip(":")] = int(parts[1])
            tot_kb = vals.get("MemTotal", 0)
            avail_kb = vals.get("MemAvailable", vals.get("MemFree", 0))
            if tot_kb > 0:
                metrics["ram_total_gb"] = f"{tot_kb / (1024 * 1024):.1f}"
                metrics["ram_used_gb"] = f"{(tot_kb - avail_kb) / (1024 * 1024):.1f}"
        except (OSError, ValueError):
            pass

    try:
        du = shutil.disk_usage(str(work_dir))
        metrics["disk_free_gb"] = f"{du.free / (1024 ** 3):.1f}"
        metrics["disk_total_gb"] = f"{du.total / (1024 ** 3):.1f}"
    except OSError:
        pass
    return metrics


def format_eta_log_line(summary: Dict[str, Any], sys_m: Dict[str, Any]) -> str:
    warn = " [WARN 24H BUDGET]" if summary["budget_warning"] else ""
    now_str = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    return (
        f"[{now_str}] [ETA] progress={summary['progress_pct']:.1f}% "
        f"stages={summary['stages_done']}/{summary['stages_total']} "
        f"cur={summary['current_stage']}:{summary['current_subtask']} "
        f"elapsed={format_hms(summary['elapsed_sec'])} "
        f"remaining={format_hms(summary['eta_sec'])} "
        f"projected={format_hms(summary['total_projected_sec'])} "
        f"finish_utc={summary['predicted_finish_utc']} "
        f"speed_x={summary['speed_ratio']:.2f} "
        f"load={sys_m['load_1m']} "
        f"ram={sys_m['ram_used_gb']}/{sys_m['ram_total_gb']}GB "
        f"disk_free={sys_m['disk_free_gb']}GB{warn}"
    )


def format_status_dashboard(summary: Dict[str, Any], sys_m: Dict[str, Any]) -> str:
    lines = [
        "==============================================================================",
        "  HG001 (NA12878) NGS PIPELINE - LIVE ETA & RESOURCE MONITOR",
        "==============================================================================",
        f"Обновлено (UTC):     {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Прогресс:            {summary['progress_pct']:.1f}% ({summary['stages_done']}/{summary['stages_total']} этапов)",
        f"Текущий этап:        {summary['current_stage']} ({summary['current_subtask']})",
        f"Прошло времени:      {format_hms(summary['elapsed_sec'])}",
        f"Осталось (ETA):      {format_hms(summary['eta_sec'])}",
        f"Прогноз всего:       {format_hms(summary['total_projected_sec'])} (лимит: {summary['budget_hours']:.0f} ч)",
        f"Ожидаемый финиш UTC: {summary['predicted_finish_utc']}",
        f"Коэф. скорости:      {summary['speed_ratio']:.2f} (1.00 = номинал aldan 16CPU)",
        f"Предупреждение 24ч:  {'ДА - ПРЕВЫШЕНИЕ БЮДЖЕТА!' if summary['budget_warning'] else 'Нет (в пределах 24 ч)'}",
        f"Ресурсы узла:        load1m={sys_m['load_1m']} | RAM={sys_m['ram_used_gb']}/{sys_m['ram_total_gb']} GB | DiskFree={sys_m['disk_free_gb']} GB",
        "------------------------------------------------------------------------------",
        f"{'STAGE':<25} {'STATUS':<8} {'UNITS':<7} {'ELAPSED':<10} {'ETA':<10} {'EST_RAM':<8}",
        "------------------------------------------------------------------------------",
    ]
    for row in summary["stages"]:
        lines.append(
            f"{row['id']:<25} {row['status']:<8} {row['units']:<7} "
            f"{format_hms(row['elapsed_sec']):<10} {format_hms(row['eta_sec']):<10} "
            f"{row['peak_ram_gb_est']:>5.1f}G"
        )
    lines.append("==============================================================================")
    return "\n".join(lines) + "\n"


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    os.replace(tmp, path)


def main() -> int:
    parser = argparse.ArgumentParser(description="Параллельный ETA-монитор пайплайна HG001")
    parser.add_argument("--weights", required=True, type=Path)
    parser.add_argument("--events", required=True, type=Path)
    parser.add_argument("--checkpoints", required=True, type=Path)
    parser.add_argument("--pipeline-log", required=True, type=Path)
    parser.add_argument("--monitor-log", required=True, type=Path)
    parser.add_argument("--status-file", required=True, type=Path)
    parser.add_argument("--work-dir", default=Path("."), type=Path)
    parser.add_argument("--budget-hours", type=float, default=24.0)
    parser.add_argument("--interval", type=int, default=60)
    parser.add_argument("--mode", choices=["full", "pilot"], default="full")
    parser.add_argument("--enabled-stages", default="")
    parser.add_argument("--once", action="store_true")
    args = parser.parse_args()

    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    weights_cfg = load_weights(args.weights)
    enabled: Optional[Set[str]] = None
    if args.enabled_stages.strip():
        enabled = {s.strip() for s in args.enabled_stages.split(",") if s.strip()}

    run_start_ts = time.time()

    def tick(write_pipeline_log: bool = True) -> None:
        events = read_events(args.events)
        done_stages, done_subtasks = read_checkpoints(args.checkpoints)
        summary = compute_eta(
            weights_cfg=weights_cfg,
            events=events,
            done_stages=done_stages,
            done_subtasks=done_subtasks,
            enabled_stages=enabled,
            mode=args.mode,
            now_ts=time.time(),
            run_start_ts=None if events else run_start_ts,
            budget_hours=args.budget_hours,
        )
        sys_m = read_sys_metrics(args.work_dir)
        dashboard = format_status_dashboard(summary, sys_m)
        atomic_write_text(args.status_file, dashboard)

        eta_line = format_eta_log_line(summary, sys_m)
        args.monitor_log.parent.mkdir(parents=True, exist_ok=True)
        with args.monitor_log.open("a", encoding="utf-8", newline="\n") as mf:
            mf.write(eta_line + "\n")
        if write_pipeline_log:
            args.pipeline_log.parent.mkdir(parents=True, exist_ok=True)
            with args.pipeline_log.open("a", encoding="utf-8", newline="\n") as pf:
                pf.write(eta_line + "\n")

    if args.once:
        tick(write_pipeline_log=False)
        sys.stdout.write(args.status_file.read_text(encoding="utf-8"))
        return 0

    while not _STOP_REQUESTED:
        tick(write_pipeline_log=True)
        for _ in range(max(1, args.interval)):
            if _STOP_REQUESTED:
                break
            time.sleep(1)

    tick(write_pipeline_log=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
