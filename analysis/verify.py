"""Reconcile saved tables. Requires Python 3.10+ and no external packages."""
import csv
from collections import Counter
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def table(name, base=DATA):
    with (base / (name + ".tsv")).open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def total(rows, field):
    return sum(int(r[field]) for r in rows)


def check(ok, label):
    if not ok:
        raise ValueError(label)


def run():
    manifest = table("libraries_urls", ROOT / "pipeline/config")
    active = {r["filename"] for r in manifest if r["enabled"] == "1"}
    raw, fp, tg = table("seqkit"), table("fastp"), table("multiqc_trim_galore")
    check(len(active) == len(raw) == 80 and active == {r["file"] for r in raw}, "FASTQ inventory")
    check(all(r["status"] == "OK" for r in table("input_check")), "Input check")
    check(len(fp) == 8 and len(tg) == 16 and len(table("multiqc_fastqc")) == 96, "QC inventory")
    for group in fp:
        lib, lane = group["group"].split("_")
        ends = []
        for mate in ("R1", "R2"):
            matches = [r for r in raw if r["file"].startswith(lib + "_") and f"_{lane}_{mate}_" in r["file"]]
            t, = [r for r in tg if r["Sample"] == f"{lib}_{lane}_{mate}"]
            n = total(matches, "num_seqs")
            check(len(matches) == 5 and n * 2 == int(group["total_reads"]) == int(group["after_reads"]), "Pairs")
            check(n == int(t["pairs_analyzed"]) == int(t["reads_written"]) + int(t["pairs_removed"]), "Trim count")
            ends.append(t["reads_written"])
        check(ends[0] == ends[1], "Different number of mates")
    bases = total(raw, "sum_len")
    check(bases == total(fp, "total_bases") == 40411016088, "Bases")
    kept = total(tg, "reads_written")
    primary = int((DATA / "HG001.markdup.flagstat.txt").read_text().splitlines()[1].split()[0])
    check(kept == primary == 265666344, "MarkDuplicates")
    print(f"Pairs {total(raw,'num_seqs')//2:,} -> {kept//2:,}. Q30 {total(fp,'q30_bases')/bases:.4%}")
    for m in (1, 2):
        subset = [r for r in tg if r["Sample"].endswith(f"R{m}")]
        print(f"R{m} Q30 {total(fp,f'r{m}_q30_bases')/total(fp,f'r{m}_total_bases'):.4%}, "
              f"quality trimmed {total(subset,'quality_trimmed_bp'):,} bases")
    c1, c2 = (table("HG001." + stage + ".coverage")[:22] for stage in ("markdup", "bqsr"))
    check([r["#rname"] for r in c2] == list(map(str, range(1,23))), "Autosomes")
    check(all(all(a[k] == b[k] for k in ("#rname","meandepth","covbases","numreads")) for a,b in zip(c1,c2)), "Coverage before/after")
    avg = sum(float(r["meandepth"]) * int(r["endpos"]) for r in c2) / total(c2,"endpos")
    print(f"Autosomal depth {avg:.4f}, breadth {total(c2,'covbases')/total(c2,'endpos'):.4%}")
    hist = Counter({float(r["depth"]): int(r["positions"]) for r in table("depth_histogram")})
    print(f"deepTools {hist.total():,} points, >=10x {sum(v for k,v in hist.items() if k>=10)/hist.total():.4%}")
    sn = []
    for label in ("speedseq.norm","final.filtered"):
        lines = (DATA / f"HG001.{label}.bcftools_stats.txt").read_text().splitlines()
        stats = {r[2]: int(r[3]) for r in (x.split("\t") for x in lines) if r[0]=="SN"}
        sn.append(stats)
        dp = {int(r[2]): int(r[3]) for r in (x.split("\t") for x in lines) if r[0]=="DP"}
        check(sum(dp.values()) == stats["number of records:"] == 3876653, "DP histogram")
    check(sn[0] == sn[1], "Soft filter")
    ann = {r["metric"]: int(r["count"]) for r in table("annotation_counts")}
    check(ann["total_variants"] == ann["annotated_with_ANN"] == sn[1]["number of records:"] and not ann["without_ANN"], "ANN")
    print(f"VCF records {sum(dp.values()):,}, DP<4 {sum(v for d,v in dp.items() if d<4):,}, mode {max(dp,key=dp.get)}")
    rows = table("benchmarks")
    bench = {(r["run"],r["Type"],r["Filter"]):r for r in rows}
    check(len(bench) == len(rows) == 108, "Benchmark rows")
    for key, r in bench.items():
        check(int(r["TRUTH.TP"])+int(r["TRUTH.FN"]) == int(r["TRUTH.TOTAL"]), key)
        qtp = int(r["QUERY.TOTAL"]) - int(r["QUERY.UNK"]) - int(r["QUERY.FP"])
        p = qtp / (qtp+int(r["QUERY.FP"]))
        recall = int(r["TRUTH.TP"])/int(r["TRUTH.TOTAL"])
        for name, value in (("Precision",p), ("Recall",recall), ("F1_Score",2*p*recall/(p+recall))):
            check(abs(value - float(r["METRIC."+name])) < 1.6e-6, (key,name))
    for r in table("strata"):
        if r["Subtype"] == r["Subset"] == r["QQ"] == r["Genotype"] == "*":
            b = bench[r["run"],r["Type"],r["Filter"]]
            check(int(r["QUERY.TP"]) + int(b["QUERY.FP"]) + int(b["QUERY.UNK"]) == int(b["QUERY.TOTAL"]), "Query TP")
    def f1(tag, typ):
        return float(bench[tag,typ,"PASS"]["METRIC.F1_Score"])
    def mean(tag):
        return (f1(tag,"SNP")+f1(tag,"INDEL"))/2
    grid = []
    for r in table("tuning_grid"):
        if r["step"] == "dragmap_sw":
            continue
        tag = {"baseline":"base","speedseq_q":"q"+r["param_value"],"bcftools_filter":r["param_value"]}[r["step"]]
        check(abs(mean("tune_w1_"+tag)-float(r["mean_f1"]))<5.1e-7,tag)
        if r["step"]=="bcftools_filter":
            grid.append((float(r["mean_f1"]),tag))
    check(len(grid)==18, "Parameter grid")
    print("W1 tied best:", [t for m,t in grid if m==max(grid)[0]])
    for first,last in [("tune_w1_base","tune_w1_dp4_q1_mqm0"),("holdout_w2_base","holdout_w2_best"),("happy_base_autosomes","happy_final_autosomes")]:
        print(f"{first} -> {last}: {mean(first):.7f} -> {mean(last):.7f} ({100*(mean(last)-mean(first)):+.5f} pp)")
        for typ in ("SNP","INDEL"):
            a,b = (bench[tag,typ,"PASS"] for tag in (first,last))
            check(a["TRUTH.TOTAL"]==b["TRUTH.TOTAL"],"Comparable truth")
            print(" ",typ,"delta FP, FN",int(b["QUERY.FP"])-int(a["QUERY.FP"]),int(b["TRUTH.FN"])-int(a["TRUTH.FN"]))
    res = table("resources")
    print(f"Profiled commands {len(res)}, sum {total(res,'wall_sec')} s, max RSS {max(int(i['peak_rss_mb']) for i in res)} MiB")
    events = table("timeline")
    dt = lambda r: datetime.fromisoformat(r["local_time"])
    active = sum((dt(b)-dt(a)).total_seconds() for a,b in zip(events[::2],events[1::2]))
    print("Time span",dt(events[-1])-dt(events[0]),"active stage intervals",active,"s")
    print("OK")


if __name__ == "__main__":
    run()
