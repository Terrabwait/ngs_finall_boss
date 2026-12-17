"""Plot HG001 measurements on the shared PDF and SVG drawing surface."""
import ast
import csv
from collections import Counter
from datetime import datetime
from statistics import mean

HEIGHTS = dict(errors=116, coverage=137, indels=151, quality=177, losses=135,
               duplicates=125, chromosomes=174, depth=157, bqsr=155, control=131,
               variants=146, transfer=128, genotypes=131, effects=126, time=178,
               disk=155, tuning=148, boundaries=126, align=136)
NAVY, TEAL, RED, GREY = "#19364F", "#00756C", "#B24B28", "#496075"
GRID = "#D5E2EA"


def number(value, digits=2):
    return f"{value:,.{digits}f}".replace(",", " ").replace(".", ",")


def plot(key, read, data, rect, label, line):
    def title(s):
        label(12, 17, s, NAVY, 10, True)

    def bars(heading, items, ceiling, unit="%", precision=2, start=135):
        title(heading)
        span = 436 - start
        gap = (HEIGHTS[key] - 33) / len(items)
        for i, (name, value, color) in enumerate(items):
            y = 26 + (i + .5) * gap
            label(12, y+3, name, NAVY, 9.2)
            rect(start, y-5, span, 10, "#DFE9EF")
            rect(start, y-5, span*value/ceiling, 10, color)
            label(446, y+3, number(value, precision) + unit, color, 9.2, True)

    def axes(left, bottom, right, top, lo, hi, ticks):
        def height(v):
            return bottom-(bottom-top)*(v-lo)/(hi-lo)
        for v in ticks:
            y = height(v)
            line(left, y, right, y, GRID, .65)
            label(9, y+3, number(v, 0), GREY, 8)
        return height

    def trace(points, color, thick=1.6):
        for (a, b), (c, d) in zip(points, points[1:]):
            line(a, b, c, d, color, thick)

    if key == "quality":
        title("Среднее качество по позиции чтения, Phred")
        rows = read("fastqc_per_base_sequence_quality_plot")
        sy = axes(32, 152, 492, 46, 28, 40, range(28, 41, 3))
        sx = lambda pos: 32+(pos-1)*460/144
        for pos in (1, 25, 50, 75, 100, 125, 145):
            label(sx(pos)-5, 167, str(pos), GREY, 8)
        for i, (mate, after, color) in enumerate([
                ("R1", False, "#638CAF"), ("R1", True, NAVY),
                ("R2", False, RED), ("R2", True, TEAL)]):
            group = [r for r in rows if mate in r["Sample"] and ("_val_" in r["Sample"]) == after]
            series = [[ast.literal_eval(v) for k, v in r.items() if k != "Sample"] for r in group]
            trace([(sx(col[0][0]), sy(mean(v for _, v in col))) for col in zip(*series)], color)
            line(36+i*118, 32, 52+i*118, 32, color, 2)
            label(57+i*118, 35, mate + (" после" if after else " до"), color, 9, True)
    elif key == "losses":
        rows = read("multiqc_trim_galore")
        title("Доля исключённых пар, % от входа каждой дорожки")
        for i, lib in enumerate(("U1a", "U1b", "U2a", "U2b")):
            label(13, 46+i*24, lib, NAVY, 9.5, True)
            for j, lane in enumerate(("L001", "L002")):
                r = next(r for r in rows if r["Sample"] == f"{lib}_{lane}_R1")
                v = 100*int(r["pairs_removed"])/int(r["pairs_analyzed"])
                col = (TEAL, NAVY)[j]
                x = 70+j*220
                if i == 0:
                    label(x, 31, lane, col, 8.6, True)
                rect(x, 38+i*24, 155, 9, GRID)
                rect(x, 38+i*24, v*155/3.5, 9, col)
                label(x+161, 46+i*24, number(v)+"%", col, 9, True)
    elif key == "duplicates":
        bars("Дубликаты по Picard, % исследованных чтений основной ветки",
             [(r["Sample"], 100*float(r["PERCENT_DUPLICATION"]), TEAL)
              for r in read("multiqc_picard_dups") if ".bwa" not in r["Sample"]], .2, "%", 4, 70)
    elif key in ("chromosomes", "bqsr"):
        a, b = [read("HG001."+s+".coverage")[:22] for s in ("markdup", "bqsr")]
        if key == "chromosomes":
            title("Средняя глубина по полной длине аутосомы, ×")
            sy = axes(29, 146, 500, 33, 0, 14, [0, 5, 10, 14])
            for i, r in enumerate(b):
                v = float(r["meandepth"])
                rect(34+i*21.2, sy(v), 14, 146-sy(v), TEAL if v >= 10 else RED)
            line(29, sy(10), 500, sy(10), NAVY, 1)
        else:
            title("Средняя оценка качества оснований по аутосомам, Phred")
            sy = axes(29, 129, 500, 37, 34, 38, range(34, 39))
            for j, rows in enumerate((a, b)):
                color = (NAVY, TEAL)[j]
                label(320+90*j, 30, ("До BQSR", "После BQSR")[j], color, 9, True)
                points = [(41+i*21.2, sy(float(r["meanbaseq"]))) for i, r in enumerate(rows)]
                trace(points, color)
                for x, y in points:
                    rect(x-2, y-2, 4, 4, color)
        for i, r in enumerate(b):
            label(37+i*21.2, HEIGHTS[key]-10, r["#rname"], GREY, 8)
    elif key in ("depth", "variants"):
        if key == "depth":
            counts = {int(float(r["depth"])): int(r["positions"]) for r in read("depth_histogram")}
            cuts = [0, 1, 5, 10, 15, 20]
            heading = "deepTools  /  Доля выбранных позиций по глубине, %"
        else:
            with (data/"HG001.final.filtered.bcftools_stats.txt").open(encoding="utf-8") as src:
                counts = {int(r[2]): int(r[5]) for r in csv.reader(src, delimiter="\t") if r and r[0]=="DP"}
            cuts = [2, 4, 10, 15, 20]
            heading = "bcftools  /  Доля записей VCF по глубине DP, %"
        items = []
        for lo, hi in zip(cuts, cuts[1:] + [max(counts)+1]):
            text = f"≥{lo}" if lo==20 else str(lo) if hi==lo+1 else f"{lo}–{hi-1}"
            fraction = sum(n for d, n in counts.items() if lo<=d<hi)/sum(counts.values())
            items.append((text, 100*fraction, RED if lo < (4 if key=="variants" else 10) else TEAL))
        bars(heading, items, 50, start=70)
    elif key == "control":
        rows = read("bam")
        names = ["DRAGMAP · U1a + U1b", "BWA-MEM · U1a + U1b", "DRAGMAP · 4 библиотеки", "Контроль GIAB"]
        bars("Окно W1  /  Доля позиций с глубиной ≥10×",
             [(name, float(rows[i]["pct_ge10x"]), col) for name, i, col in
              zip(names, (0, 1, 3, 4), (NAVY, NAVY, TEAL, GREY))], 100, start=155)
    elif key == "align":
        rows = read("resources")
        title("Время картирования и сортировки общих групп, мин")
        for j, (tag, col) in enumerate([("align_", TEAL), ("bwa_", NAVY)]):
            label(100+j*200, 33, ("DRAGMAP", "BWA-MEM")[j], col, 9, True)
            for i, group in enumerate(("U1a_L001","U1a_L002","U1b_L001","U1b_L002")):
                r = next(r for r in rows if r["subtask"]==tag+group)
                t = int(r["wall_sec"])/60
                if j==0:
                    label(12, 50+i*23, group, NAVY, 9)
                rect(100+j*200, 41+i*23, t*6.2, 10, col)
                label(251+j*200, 50+i*23, number(t, 1), col, 9, True)
    elif key == "tuning":
        title("Средняя F1 на W1 при изменении DP и QUAL, %")
        grid = {r["param_value"]: float(r["mean_f1"])*100 for r in read("tuning_grid")
                if r["step"]=="bcftools_filter"}
        for i, dp in enumerate([2,4,6]):
            label(13, 63+31*i, f"DP ≥ {dp}", NAVY, 10, True)
            for j, q in enumerate([1,10,20]):
                v = grid[f"dp{dp}_q{q}_mqm0"]
                x = 95+135*j
                if i==0:
                    label(x+35, 36, f"QUAL ≥ {q}", NAVY, 9.5, True)
                best = v == max(grid.values())
                rect(x, 45+31*i, 130, 27, TEAL if best else "#C6E5E1" if v>=90 else "#DFE9EF" if v>=89 else "#F5DED4")
                label(x+45, 63+31*i, number(v,3), "#FFFFFF" if best else NAVY, 10, True)
    elif key == "transfer":
        title("Изменение средней F1 после отбора PASS, процентные пункты")
        f = {r["run"]+r["Type"]:float(r["METRIC.F1_Score"]) for r in read("benchmarks") if r["Filter"]=="PASS"}
        for i, (name,a,b) in enumerate([("W1 · подбор","tune_w1_base","tune_w1_dp4_q1_mqm0"),
                                       ("W2 · контроль","holdout_w2_base","holdout_w2_best"),
                                       ("Аутосомы","happy_base_autosomes","happy_final_autosomes")]):
            v = 100*mean(f[b+t]-f[a+t] for t in ("INDEL","SNP"))
            color = TEAL if v>0 else RED
            label(12, 45+30*i, name, NAVY, 9.5)
            rect(288+min(v,0)*675, 35+30*i, abs(v)*675, 12, color)
            label(440, 45+30*i, ("+" if v>0 else "−")+number(abs(v),3), color, 10, True)
        line(288, 27, 288, 114, NAVY)
        label(285, 124, "0", GREY, 8)
    elif key in ("genotypes", "boundaries"):
        rows = [r for r in read("strata") if r["run"]=="happy_final_autosomes" and r["Filter"]=="PASS"
                and r["QQ"]==r["Subtype"]==r["Genotype"]=="*"]
        items = []
        for typ in ("SNP", "INDEL"):
            if key=="genotypes":
                r = next(r for r in rows if r["Type"]==typ and r["Subset"]=="*")
                for gt, text, col in [("het","гетерозиготы",RED), ("homalt","гомозиготы ALT",TEAL)]:
                    items.append((typ+" · "+text, 100*float(r["TRUTH.TP."+gt])/float(r["TRUTH.TOTAL."+gt]), col))
            else:
                for s, text, col in [("TS_boundary","у границы",RED), ("TS_contained","внутри",TEAL)]:
                    r = next(r for r in rows if r["Type"]==typ and r["Subset"]==s)
                    items.append((typ+" · "+text, 100*float(r["METRIC.Recall"]), col))
        bars("Полнота PASS по генотипу, %" if key=="genotypes" else "Полнота PASS относительно границ доверенных интервалов, %", items, 100, start=147)
    elif key == "effects":
        pairs = [s.split(",") for s in (data/"snpeff.txt").read_text(encoding="utf-8").splitlines()]
        counts = {p[0].strip():int(p[1]) for p in pairs if len(p)>1 and p[1].strip().isdigit()}
        items = [(text, 100*counts[k]/counts["Number_of_effects"], col) for k,text,col in
                 [("intron_variant","Интрон",TEAL),("intergenic_region","Межгенная область",NAVY),
                  ("upstream_gene_variant","Перед геном",GREY),("downstream_gene_variant","После гена",GREY)]]
        bars("Четыре частых типа последствий в SnpEff, % от всех эффектов", items, 70, start=141)
    elif key == "time":
        rows = read("timeline")
        totals = Counter()
        for a,b in zip(rows[::2], rows[1::2]):
            totals[a["stage_or_status"][:2]] += (datetime.fromisoformat(b["local_time"])-datetime.fromisoformat(a["local_time"])).total_seconds()
        groups = [("07  Контроль BAM","07"), ("05  DRAGMAP","05"), ("06  Подготовка BAM","06"),
                  ("09  Подбор фильтра","09"), ("08  Вызов вариантов","08"),
                  ("00–04  Подготовка","00 01 02 03 04"), ("10–11  Аннотация и QC","10 11")]
        bars("Суммарное время этапов с учётом повторов, мин",
             [(name, sum(totals[s] for s in stages.split())/60, TEAL if i<3 else NAVY)
              for i,(name, stages) in enumerate(groups)], 250, "", 1, 142)
    elif key == "disk":
        title("Свободное место на диске, ГБ  /  часы от начала работы")
        rows = read("disk")
        start = datetime.fromisoformat(read("timeline")[0]["local_time"])
        sy = axes(32, 130, 495, 32, 0, 125, [0, 30, 60, 90, 120])
        sx = lambda t: 32+t*463/24
        for t in range(0,25,3):
            label(sx(t)-4, 144, str(t), GREY, 8)
        line(32, sy(15), 495, sy(15), RED)
        label(278, sy(15)-5, "Порог 15 ГБ", RED, 8.5, True)
        points = [((datetime.fromisoformat(r["local_time"])-start).total_seconds()/3600, float(r["free_gb"])) for r in rows]
        for (u,p), (v,q) in zip(points, points[1:]):
            if v-u < .1:
                line(sx(u), sy(p), sx(v), sy(q), TEAL, 1.4)
        label(288, 73, "Пауза", GREY, 9, True)
    else:
        raise KeyError(key)
