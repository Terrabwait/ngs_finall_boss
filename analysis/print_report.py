"""Build the project report and companion notes with vector figures."""
from charts import HEIGHTS, plot
import csv
import os
import posixpath
import re
from html import escape
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle

root = Path(__file__).resolve().parents[1]
docs = root / "docs"
fontdir = Path(os.environ.get("FONT_DIR", "C:/Windows/Fonts"))
for font, env, default in [("Body", "FONT_NORMAL", "segoeui.ttf"), ("Bold", "FONT_BOLD", "segoeuib.ttf")]:
    pdfmetrics.registerFont(TTFont(font, str(fontdir / os.environ.get(env,default))))
pdfmetrics.registerFontFamily("Body", normal="Body", bold="Bold")
blue, green, rust, muted, ink = "#19364F", "#00756C", "#B24B28", "#496075", "#172E41"
pale = "#E8F4F1"
width, height = A4
x = 40
w = width - 2*x


def read(name):
    with (root/"data"/(name+".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw_chart(can, path, y):
    key = path.stem
    chart_height = HEIGHTS[key]
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="920" height="{round(chart_height*920/w)}" viewBox="0 0 {w} {chart_height}">']
    def rect(l,t,b,h,col):
        can.setFillColor(colors.HexColor(col))
        can.rect(x+l,y-t-h,b,h,stroke=0,fill=1)
        svg.append(f'<rect x="{l}" y="{t}" width="{b}" height="{h}" fill="{col}"/>')
    def label(l,t,s,col=ink,size=9,strong=False):
        can.setFillColor(colors.HexColor(col))
        can.setFont("Bold" if strong else "Body",size)
        can.drawString(x+l,y-t,s)
        svg.append(f'<text x="{l}" y="{t}" fill="{col}" font-size="{size}" font-family="Segoe UI,Arial,sans-serif" font-weight="{700 if strong else 400}">{escape(s)}</text>')
    rect(0,0,w,chart_height,"#F3F7FA")
    if key not in {"errors", "indels", "coverage"}:
        def line(a,b,c,d,col,weight=1):
            can.saveState()
            can.setStrokeColor(colors.HexColor(col))
            can.setLineWidth(weight)
            can.line(x+a,y-b,x+c,y-d)
            can.restoreState()
            svg.append(f'<line x1="{a}" y1="{b}" x2="{c}" y2="{d}" stroke="{col}" stroke-width="{weight}"/>')
        plot(key, read, root/"data", rect, label, line)
    elif key=="errors":
        rows = {(r["run"],r["Type"]):r for r in read("benchmarks") if r["Filter"]=="PASS"}
        label(12,17,"Изменение числа ошибок на аутосомах",blue,10,True)
        label(323,17,"меньше FP",green,9,True)
        label(405,17,"больше FN",rust,9,True)
        for j,t in enumerate(["SNP","INDEL"]):
            a,b = (rows["happy_"+run+"_autosomes",t] for run in ["base","final"])
            top=29+j*41
            label(13,top+15,t,blue,10,True)
            for i,(k,color) in enumerate([("QUERY.FP",green),("TRUTH.FN",rust)]):
                v=int(b[k])-int(a[k])
                length=abs(v)*370/7500
                rect(71,top+15*i,length,10,color)
                label(77+length,top+9+15*i,f"{v:+,}".replace(","," ").replace("-","−"),color,9,True)
    else:
        if key=="indels":
            values = [r for r in read("strata") if "final" in r["run"] and r["Filter"]=="PASS" and
                      r["Subset"]=="*" and r["QQ"]=="*" and r["Subtype"].startswith(("D","I"))]
            label(12,17,"Полнота среди эталонных INDEL, %",blue,10,True)
            entries = []
            for group,desc in [("D","Делеции"),("I","Вставки")]:
                for tag,interval in [("1_5","1–5"),("6_15","6–15"),("16_PLUS","≥16")]:
                    a,=[r for r in values if r["Subtype"]==group+tag]
                    entries.append((desc+"  "+interval,100*float(a["METRIC.Recall"]),green if group=="D" else rust))
        else:
            txt=(root/"data/genome_results.txt").read_text(encoding="utf-8")
            label(12,17,"Охват по Qualimap после MarkDuplicates, % референса",blue,10,True)
            entries=[]
            for n in (1,5,10,20,30):
                v=re.search(r"There is a ([\d.]+)% .*? >= "+str(n)+r"X",txt)[1]
                entries.append((f"Глубина ≥{n}×",float(v),green if n==10 else blue))
        for j,(tag,v,color) in enumerate(entries):
            top=28+j*20
            label(12,top+9,tag,blue,9.3)
            rect(108,top,343,10,"#DDE7EE")
            rect(108,top,v*3.43,10,color)
            label(461,top+9,f"{v:.2f}%".replace(".",","),color,9,True)
    path.parent.mkdir(exist_ok=True)
    path.write_text("\n".join(svg+["</svg>"])+"\n",encoding="utf-8",newline="\n")
    return y-chart_height-11


def rich(s):
    s=escape(s.replace(chr(96),""))
    def link(m):
        label, addr = m.groups()
        if not addr.startswith("https://"):
            addr = "https://github.com/Terrabwait/ngs_finall_boss/blob/main/" + posixpath.normpath("docs/" + addr)
        return f'<link href="{addr}" color="#00756C"><u>{label}</u></link>'
    s=re.sub(r"\[([^\]]+)\]\(([^)]+)\)",link,s)
    return re.sub(r"\*\*(.+?)\*\*",r"<b>\1</b>",s)


def build(src, target, series):
    raw=(docs/src).read_text(encoding="utf-8")
    title,*sections=raw.strip().split("\n## ")
    name=title.splitlines()[0].strip("# ")
    can=Canvas(str(docs/target),pagesize=A4,invariant=1)
    can.setTitle(name)
    can.setAuthor("NGS / HG001")
    for number,section in enumerate(sections,1):
        heading,content=section.split("\n",1)
        blocks=content.strip().split("\n\n")
        def paragraph(s,size,lead,col,font="Body"):
            p=Paragraph(rich(s),ParagraphStyle("p",fontName=font,textColor=colors.HexColor(col),fontSize=size,leading=lead,splitLongWords=0))
            return p,p.wrap(w,800)[1]
        def page(scale, render):
            y=height-68
            for b in ["## "+heading]+blocks:
                b=b.strip()
                if not b:
                    continue
                if b.startswith("|"):
                    rows=[[t.strip() for t in s.strip("|").split("|")] for s in b.splitlines() if not re.match(r"\|[-:| ]+$",s)]
                    size=9.6*scale
                    def widths():
                        return [max(pdfmetrics.stringWidth(cell,"Bold",size) for cell in col)+14 for col in zip(*rows)]
                    while sum(widths())>w:
                        size-=.1
                    cols=widths()
                    if size<7.3:
                        raise ValueError(f"Table type too small {size} {rows[0]}")
                    cols=[c+(w-sum(cols))/len(cols) for c in cols]
                    rh=21.5*scale
                    for i,row in enumerate(rows):
                        if render:
                            can.setFillColor(colors.HexColor(blue if i==0 else ("#EEF4F7" if i%2 else "#F9FBFC")))
                            can.rect(x,y-rh,w,rh,fill=1,stroke=0)
                            col_x=x
                            for j,cell in enumerate(row):
                                can.setFont("Bold" if i==0 or j==0 else "Body",size)
                                can.setFillColor(colors.HexColor("#FFFFFF" if i==0 else ink))
                                base=y-rh*.5-size*.345
                                if j==0:can.drawString(col_x+6,base,cell)
                                else:can.drawRightString(col_x+cols[j]-6,base,cell)
                                col_x+=cols[j]
                        y-=rh
                    y-=11*scale
                elif b.startswith("!["):
                    path=docs/re.search(r"\(([^)]+)\)",b)[1]
                    if render:
                        y=draw_chart(can,path,y)
                    else:
                        y-=HEIGHTS[path.stem]+11
                else:
                    if b.startswith("## "):
                        spec=(20.5,26,blue,"Bold")
                    elif b.startswith("### "):
                        spec=(12.2,15.2,green,"Bold")
                        y-=2*scale
                    elif b.startswith(("**Данные**","**Материалы**","**Источники**")):
                        spec=(8.8,11.4,muted,"Body")
                    else:
                        spec=(10.8,14.4,ink,"Body")
                    p,ph=paragraph(b.lstrip("# ").replace("\n"," "),spec[0]*scale,spec[1]*scale,*spec[2:])
                    if render:
                        p.drawOn(can,x,y-ph)
                    y-=ph+(5 if b.startswith("###") else 10)*scale
            return y
        scale=1.075
        while page(scale,False)<51 and scale>.835:
            scale-=.01
        if page(scale,False)<50:raise ValueError((heading,page(scale,False)))
        can.bookmarkPage(str(number))
        can.addOutlineEntry(heading,str(number))
        can.setFillColor(colors.HexColor(green))
        can.setFont("Bold",9.6)
        can.drawString(x,height-36,series)
        can.setFillColor(colors.HexColor(muted))
        can.setFont("Body",9.2)
        can.drawRightString(width-x,height-36,name)
        can.setStrokeColor(colors.HexColor("#C8D9DF"))
        can.line(x,height-48,width-x,height-48)
        y=page(scale,True)
        print(target,number,round(scale,2),round(y))
        can.line(x,41,width-x,41)
        can.setFillColor(colors.HexColor(muted))
        can.setFont("Body",8.5)
        can.drawString(x,25,"Учебная практика     /     Анализ данных NGS     /     2026")
        can.setFont("Bold",9.4)
        can.drawRightString(width-x,25,f"{number:02}   /   {len(sections):02}")
        can.showPage()
    can.save()


if __name__=="__main__":
    build("REPORT.md","HG001.pdf","HG001    /    РЕЗУЛЬТАТЫ")
    if (docs/"THEORY.md").exists():
        build("THEORY.md","NGS-questions.pdf","NGS    /    КОЛЛОКВИУМ")
