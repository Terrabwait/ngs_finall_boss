#!/usr/bin/env python3
"""
Комплексная верификация мульти-окруженческого пайплайна HG001 (hg001_pipeline_multienv):
1. Отсутствие CRLF (\r\n) во всех Linux-файлах (.sh, .tsv, .env, .conf, .yml, .json, .py)
2. Проверка 7 изолированных YAML-окружений (01_qc.yml .. 07_happy.yml)
3. Полнота config/libraries_urls.tsv (160 записей, 80 активных U1a..U2b), references_urls.tsv, samples.tsv
4. Компиляция всех Python-скриптов (py_compile)
5. Юнит-тесты eta_monitor.py, generate_windows.py, build_multiqc_custom.py
6. Mock-тест входов в окружения без conda activate (setup_env_entrypoints.sh + bin/<tool> + run_in_env.sh)
7. Проверка синтаксиса bash -n для всех .sh, --dry-run (full + pilot) и --status
"""

import csv
import os
import py_compile
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import eta_monitor  # noqa: E402
import generate_windows  # noqa: E402
import build_multiqc_custom  # noqa: E402


def find_bash() -> str:
    if os.name == "nt":
        git_bash = r"C:\Program Files\Git\bin\bash.exe"
        if Path(git_bash).exists():
            return git_bash
    return shutil.which("bash") or "bash"


def check_no_crlf() -> None:
    exts = {".sh", ".tsv", ".env", ".conf", ".yml", ".json", ".py"}
    bad = []
    for p in ROOT.rglob("*"):
        if p.is_file() and p.suffix in exts:
            if b"\r\n" in p.read_bytes():
                bad.append(str(p.relative_to(ROOT)))
    assert not bad, f"Обнаружены CRLF-окончания строк в файлах: {bad}"
    print("[PASS] Проверка LF-окончаний: 0 файлов с CRLF.")


def check_env_yamls() -> None:
    expected = {
        "01_qc.yml": "hg001_qc",
        "02_align.yml": "hg001_align",
        "03_gatk.yml": "hg001_gatk",
        "04_qualimap.yml": "hg001_qualimap",
        "05_call.yml": "hg001_call",
        "06_snpeff.yml": "hg001_snpeff",
        "07_happy.yml": "hg001_happy",
    }
    seen_names = set()
    for fname, exp_name in expected.items():
        p = ROOT / "envs" / fname
        assert p.exists(), f"Отсутствует YAML окружения: {p}"
        txt = p.read_text(encoding="utf-8")
        assert f"name: {exp_name}" in txt, f"Неверное имя окружения в {fname}"
        assert "nodefaults" in txt, f"В {fname} должен использоваться nodefaults вместо defaults"
        seen_names.add(exp_name)
    assert len(seen_names) == 7
    qc_txt = (ROOT / "envs" / "01_qc.yml").read_text(encoding="utf-8")
    assert "<3.12" not in qc_txt and "python=3.12" in qc_txt, "01_qc.yml должен использовать python=3.12 под deeptools=4.1.0"
    call_txt = (ROOT / "envs" / "05_call.yml").read_text(encoding="utf-8")
    assert "bcftools=1.25" not in call_txt, "05_call.yml не должен содержать bcftools=1.25 (конфликт htslib с freebayes=1.3.10)"
    print("[PASS] Проверка 7 изолированных YAML-окружений (01_qc..07_happy, без SAT-конфликтов).")


def check_manifests() -> None:
    lib_tsv = ROOT / "config" / "libraries_urls.tsv"
    rows = list(csv.DictReader(lib_tsv.open("r", encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 160, f"Ожидалось 160 строк, получено {len(rows)}"

    fnames = [r["filename"] for r in rows]
    assert len(set(fnames)) == 160

    md5_re = re.compile(r"^[0-9a-f]{32}$")
    r1_keys, r2_keys = set(), set()
    for r in rows:
        assert md5_re.match(r["md5"])
        assert r["url"].startswith("https://") and r["url"].endswith(r["filename"])
        key = (r["library"], r["lane"], r["part"])
        (r1_keys if r["mate"] == "R1" else r2_keys).add(key)
    assert r1_keys == r2_keys and len(r1_keys) == 80

    enabled_rows = [r for r in rows if r["enabled"] == "1"]
    assert len(enabled_rows) == 80
    assert {r["library"] for r in enabled_rows} == {"U1a", "U1b", "U2a", "U2b"}

    samples = list(csv.DictReader((ROOT / "config" / "samples.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    assert len(samples) == 16
    enabled_samples = [s for s in samples if s["enabled"] == "1"]
    assert len(enabled_samples) == 8
    assert len([s for s in enabled_samples if s["bwa_control"] == "1"]) == 4
    print("[PASS] Проверка манифестов (160 FASTQ, 80 активных/4 библ. под 200 ГБ + MD5 + samples).")


def check_py_compile() -> None:
    py_files = list(ROOT.rglob("*.py"))
    for p in py_files:
        py_compile.compile(str(p), doraise=True)
    print(f"[PASS] py_compile успешен для {len(py_files)} Python-файлов.")


def test_eta_monitor() -> None:
    weights = eta_monitor.load_weights(ROOT / "config" / "stage_weights.json")
    t0 = 1_700_000_000.0
    events = [
        {"ts": t0, "event": "pipeline_start", "stage": "pipeline", "subtask": "full"},
        {"ts": t0 + 30, "event": "stage_done", "stage": "00_entrypoints", "duration_sec": 30},
        {"ts": t0 + 630, "event": "stage_done", "stage": "01_prepare_inputs", "duration_sec": 600},
        {"ts": t0 + 6630, "event": "stage_done", "stage": "02_qc_raw", "duration_sec": 6000},
        {"ts": t0 + 7000, "event": "stage_start", "stage": "05_align_dragmap", "subtask": "U1a_L001"},
        {"ts": t0 + 8000, "event": "subtask_done", "stage": "05_align_dragmap", "subtask": "U1a_L001", "units_done": 1, "units_total": 8, "duration_sec": 1000},
        {"ts": t0 + 9000, "event": "subtask_done", "stage": "05_align_dragmap", "subtask": "U1a_L002", "units_done": 2, "units_total": 8, "duration_sec": 1000},
    ]
    res = eta_monitor.compute_eta(
        weights_cfg=weights,
        events=events,
        done_stages={"00_entrypoints", "01_prepare_inputs", "02_qc_raw"},
        done_subtasks={"05_align_dragmap": [("U1a_L001", 1000.0), ("U1a_L002", 1000.0)]},
        mode="full",
        now_ts=t0 + 9000,
        budget_hours=24.0,
    )
    assert res["speed_ratio"] > 1.2
    assert res["stages_done"] == 3
    assert res["budget_warning"] is True
    line = eta_monitor.format_eta_log_line(res, eta_monitor.read_sys_metrics(ROOT))
    assert "[ETA]" in line and "[WARN 24H BUDGET]" in line
    print("[PASS] Юнит-тесты eta_monitor.py (калибровка ETA, 00_entrypoints, предупреждение 24ч).")


def test_generate_windows_and_multiqc() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        fai = tmp_p / "ref.fa.fai"
        fai.write_text("".join(f"{c}\t25000000\t0\t60\t61\n" for c in range(1, 23)), encoding="utf-8")
        inc = tmp_p / "ceph18.bed"
        inc.write_text("1\t0\t15000000\n20\t5000000\t22000000\n", encoding="utf-8")
        lengths = generate_windows.read_fai(fai)
        wins = generate_windows.make_autosome_windows(lengths, 10_000_000, generate_windows.read_bed3(inc))
        assert len(wins) == 5

        res_dir, log_dir, out_dir = tmp_p / "results", tmp_p / "logs", tmp_p / "mqc_custom"
        (res_dir / "benchmark").mkdir(parents=True)
        log_dir.mkdir(parents=True)
        (res_dir / "benchmark" / "happy_base_autosomes.summary.csv").write_text(
            "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.FP,METRIC.Precision,METRIC.Recall,METRIC.F1_Score\n"
            "SNP,ALL,1000,10,5,0.995,0.990,0.992\n",
            encoding="utf-8",
        )
        (res_dir / "benchmark" / "happy_final_autosomes.summary.csv").write_text(
            "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.FP,METRIC.Precision,METRIC.Recall,METRIC.F1_Score\n"
            "SNP,ALL,1000,10,110,0.901,0.990,0.900\n"
            "SNP,PASS,995,5,5,0.995,0.995,0.995\n",
            encoding="utf-8",
        )
        (log_dir / "resource_profile.tsv").write_text(
            "timestamp_utc\tstage\tsubtask\twall_sec\tuser_sec\tsys_sec\tpeak_rss_mb\texit_code\tcommand\n"
            "2026-12-06T00:00:00Z\t05_align_dragmap\tU1a\t120\t1000\t20\t38000\t0\tdragen-os\n",
            encoding="utf-8",
        )
        assert build_multiqc_custom.write_happy_mqc(res_dir / "benchmark", out_dir / "happy_accuracy_mqc.tsv") == 2
        mqc_txt = (out_dir / "happy_accuracy_mqc.tsv").read_text(encoding="utf-8")
        assert "happy_final_autosomes_SNP\thappy_final_autosomes\tSNP\t995\t5\t5\t0.995\t0.995\t0.995" in mqc_txt
        assert "happy_base_autosomes_SNP\thappy_base_autosomes\tSNP\t1000\t10\t5\t0.995\t0.990\t0.992" in mqc_txt
        assert build_multiqc_custom.aggregate_resource_profile(log_dir / "resource_profile.tsv", out_dir / "resource_profile_mqc.tsv") == 1
    print("[PASS] Юнит-тесты generate_windows.py и build_multiqc_custom.py.")


def test_mock_no_activate_entrypoints(bash_exe: str) -> None:
    """Проверяет, что каждая обёртка bin/<tool> и run_in_env.sh изолируют CONDA_PREFIX без conda activate."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        copy_root = tmp_p / "hg001_pipeline_multienv"
        shutil.copytree(ROOT, copy_root)

        mock_conda = tmp_p / "mock_conda"
        for env_name, exe_name in [
            ("hg001_gatk", "gatk"),
            ("hg001_qualimap", "qualimap"),
            ("hg001_align", "samtools"),
            ("hg001_qc", "fastqc"),
        ]:
            eb = mock_conda / "envs" / env_name / "bin"
            eb.mkdir(parents=True, exist_ok=True)
            tool = eb / exe_name
            tool.write_text(
                "#!/usr/bin/env bash\n"
                "echo \"EXE=$0 CONDA_PREFIX=${CONDA_PREFIX:-} DISPLAY=${DISPLAY:-UNSET} ARG1=${1:-}\"\n",
                encoding="utf-8",
                newline="\n",
            )
            os.chmod(tool, 0o755)

        mock_conf = tmp_p / "mock_envs.conf"
        # Преобразуем Windows путь к POSIX виду для Git Bash (/c/...)
        mc_posix = subprocess.run(
            [bash_exe, "-c", "cygpath -u \"$1\"", "_", str(mock_conda)],
            check=True, stdout=subprocess.PIPE, text=True
        ).stdout.strip()
        mock_conf.write_text(
            f'CONDA_BASE_DIRS="{mc_posix}"\n'
            'ENV_NAME_QC="hg001_qc"\n'
            'ENV_NAME_ALIGN="hg001_align"\n'
            'ENV_NAME_GATK="hg001_gatk"\n'
            'ENV_NAME_QUALIMAP="hg001_qualimap"\n'
            'ENV_NAME_CALL="hg001_call"\n'
            'ENV_NAME_SNPEFF="hg001_snpeff"\n'
            'ENV_NAME_HAPPY="hg001_happy"\n',
            encoding="utf-8",
            newline="\n",
        )

        subprocess.run(
            [bash_exe, str(copy_root / "scripts" / "setup_env_entrypoints.sh"), "--config", str(mock_conf), "--force", "--quiet"],
            check=True,
        )

        gatk_out = subprocess.run(
            [bash_exe, str(copy_root / "bin" / "gatk"), "MarkDuplicates"],
            check=True, stdout=subprocess.PIPE, text=True
        ).stdout.strip()
        assert "hg001_gatk" in gatk_out and "ARG1=MarkDuplicates" in gatk_out, f"Неверный вывод gatk wrapper: {gatk_out}"

        qm_env = dict(os.environ)
        qm_env["DISPLAY"] = ":99"
        qm_out = subprocess.run(
            [bash_exe, str(copy_root / "bin" / "qualimap"), "bamqc"],
            check=True, stdout=subprocess.PIPE, text=True, env=qm_env
        ).stdout.strip()
        assert "hg001_qualimap" in qm_out and "DISPLAY=UNSET" in qm_out, f"Неверный вывод qualimap wrapper: {qm_out}"

        rie_env = dict(os.environ)
        rie_env["RUN_IN_ENV_CONF"] = str(mock_conf)
        rie_out = subprocess.run(
            [bash_exe, str(copy_root / "scripts" / "run_in_env.sh"), "align", "samtools", "quickcheck"],
            check=True, stdout=subprocess.PIPE, text=True, env=rie_env
        ).stdout.strip()
        assert "hg001_align" in rie_out and "ARG1=quickcheck" in rie_out, f"Неверный вывод run_in_env.sh: {rie_out}"
    print("[PASS] Mock-тест входов без conda activate (bin/gatk, bin/qualimap, run_in_env.sh).")


def test_check_inputs(bash_exe: str) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        copy_root = Path(tmp) / "hg001_pipeline_multienv"
        (copy_root / "config").mkdir(parents=True)
        (copy_root / "scripts").mkdir(parents=True)
        for fname in ("pipeline.env", "envs.conf", "references_urls.tsv", "libraries_urls.tsv"):
            shutil.copy2(ROOT / "config" / fname, copy_root / "config" / fname)
        shutil.copy2(ROOT / "check_inputs.sh", copy_root / "check_inputs.sh")
        shutil.copy2(ROOT / "scripts" / "check_inputs.py", copy_root / "scripts" / "check_inputs.py")

        r1 = subprocess.run(
            [bash_exe, str(copy_root / "check_inputs.sh"), "--pilot"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        assert r1.returncode == 1, f"Ожидался код 1 при пустых data/ и refs/, получено {r1.returncode}"
        tsv = copy_root / "logs_pilot" / "input_files_check.tsv"
        assert tsv.exists(), "Отчёт logs_pilot/input_files_check.tsv не создан"
        tsv_txt = tsv.read_text(encoding="utf-8")
        assert "U1a_ACAGTG_L001_R1_001.fastq.gz\tREQUIRED\tMISSING" in tsv_txt
        assert "hs37d5_fa_gz\tREQUIRED\tMISSING" in tsv_txt

        fq_dir = copy_root / "data" / "raw" / "U1a"
        fq_dir.mkdir(parents=True)
        (fq_dir / "U1a_ACAGTG_L001_R1_001.fastq.gz").write_bytes(b"0" * 100)
        r2 = subprocess.run(
            [bash_exe, str(copy_root / "check_inputs.sh"), "--pilot"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        assert r2.returncode == 1
        tsv_txt2 = tsv.read_text(encoding="utf-8")
        assert "U1a_ACAGTG_L001_R1_001.fastq.gz\tREQUIRED\tSIZE_MISMATCH" in tsv_txt2
    print("[PASS] Юнит-тесты check_inputs.sh / check_inputs.py (MISSING и SIZE_MISMATCH).")


def check_bash_syntax_and_dry_run(bash_exe: str) -> None:
    sh_files = sorted([str(p) for p in ROOT.rglob("*.sh")])
    for sf in sh_files:
        subprocess.run([bash_exe, "-n", sf], check=True)
    print(f"[PASS] bash -n синтаксис прошёл для {len(sh_files)} скриптов ({bash_exe}).")

    with tempfile.TemporaryDirectory() as tmp:
        copy_root = Path(tmp) / "hg001_pipeline_multienv"
        shutil.copytree(ROOT, copy_root)
        r1 = subprocess.run([bash_exe, str(copy_root / "run_pipeline.sh"), "--dry-run"], check=True, stdout=subprocess.PIPE, text=True)
        assert "00_entrypoints" in r1.stdout and "11_multiqc_summary" in r1.stdout
        r2 = subprocess.run([bash_exe, str(copy_root / "run_pipeline.sh"), "--pilot", "--dry-run"], check=True, stdout=subprocess.PIPE, text=True)
        assert "results_pilot" in r2.stdout
        r3 = subprocess.run([bash_exe, str(copy_root / "run_pipeline.sh"), "--status"], check=True, stdout=subprocess.PIPE, text=True)
        assert "LIVE ETA & RESOURCE MONITOR" in r3.stdout
        subprocess.run([bash_exe, str(copy_root / "scripts" / "setup_env_entrypoints.sh"), "--check", "--quiet"], check=True)
        assert (copy_root / "logs" / "entrypoints_report.tsv").exists()

        # A pre-existing bin/python3 may be locked by the ETA process on Windows.
        # Exercise a clean pilot setup independently of the preceding --check.
        pilot_root = Path(tmp) / "clean_pilot"
        shutil.copytree(ROOT, pilot_root)
        subprocess.run(
            [bash_exe, str(pilot_root / "run_pipeline.sh"), "--pilot", "--only-stage", "00_entrypoints"],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        ckpt_done = pilot_root / "state_pilot" / "checkpoints" / "00_entrypoints.done"
        assert ckpt_done.exists(), "Отсутствует checkpoint файл state_pilot/checkpoints/00_entrypoints.done"
        ckpt_txt = ckpt_done.read_text(encoding="utf-8")
        assert "status=OK" in ckpt_txt and "stage=00_entrypoints" in ckpt_txt, f"Некорректный checkpoint: {ckpt_txt}"
    print("[PASS] Изолированный --dry-run (full + pilot), --status, setup_env_entrypoints.sh --check и --pilot --only-stage 00_entrypoints пройдены.")


def main() -> int:
    bash_exe = find_bash()
    check_no_crlf()
    check_env_yamls()
    check_manifests()
    check_py_compile()
    test_eta_monitor()
    test_generate_windows_and_multiqc()
    test_mock_no_activate_entrypoints(bash_exe)
    test_check_inputs(bash_exe)
    check_bash_syntax_and_dry_run(bash_exe)
    print("\nALL MULTI-ENV PIPELINE VERIFICATION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
