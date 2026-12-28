from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import io, fitz
pdfmetrics.registerFont(TTFont('Serif', '/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf'))
d=fitz.open('tmp/pdfs/Erdos478_102_185.pdf')
assert len(d)==7
w,h=d[0].rect.width,d[0].rect.height
titles=['主要结论','两条游走共用三个标号','成对顶点图的点线表示','根据中间边选择计数方向','许多起点共用的仿射映射','最后一步的关联数与指数合并','从计数定理回到真实阶乘']
temp=io.BytesIO()
c=canvas.Canvas(temp,pagesize=(w,h))
for n in range(len(d)):
    c.setStrokeGray(.4); c.setFillGray(.2); c.setLineWidth(.45)
    c.setFont('Serif',8.4)
    c.drawString(62,h-35,'ERDŐS   /   478')
    c.drawRightString(w-62,h-35,'FACTORIAL  RESIDUES      /      102  /  185')
    c.line(62,h-42,w-62,h-42)
    c.setFont('Serif',9)
    c.drawCentredString(w/2,28,str(n+1))
    c.showPage()
c.save()
hdr=fitz.open(stream=temp.getvalue(),filetype="pdf")
for n,p in enumerate(d):
    p.show_pdf_page(p.rect,hdr,n)
d.set_toc([[1,t,i+1] for i,t in enumerate(titles)])
d.set_metadata({'title':'模素数的不同阶乘值个数','subject':'Erdős 第 478 题的部分结果','keywords':'factorial residues, prime fields, point-line incidences, three-step walks'})
Path('output/pdf').mkdir(exist_ok=True,parents=True)
d.save('output/pdf/Erdos478_102_185.pdf',garbage=4,deflate=True)
