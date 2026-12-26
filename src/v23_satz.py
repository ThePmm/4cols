"""Setzt das Manuskript in HTML und als A4-Druckfassung."""
import base64
import html
from pathlib import Path
import re
import sys
import pymupdf as pdf
from markdown_it import MarkdownIt
import matplotlib

ROOT = Path(__file__).resolve().parents[1]
BOOK = ROOT/'beweis'
WORK = ROOT/'results'/'v23_work'
FONTS = Path(matplotlib.get_data_path())/'fonts'/'ttf'
HTML = MarkdownIt('commonmark',{'html':True}).enable('table')
BLUE = (23/255,47/255,67/255)
TEAL = (15/255,106/255,101/255)
GRAY = (73/255,98/255,115/255)
LINE = (.79,.84,.86)


def content():
    sections = (BOOK/'Beweis.md').read_text().split('\n## ')
    for i,frag in enumerate(sections):
        title = re.sub('^# +','',frag.splitlines()[0])
        book = HTML.render(('## ' if i else '')+frag)
        yield i,title,book


def fonts():
    for family,file in [('Text','DejaVuSerif'),('Lab','DejaVuSans'),('Cmd','DejaVuSansMono')]:
        for weight,style,tail in [('normal','normal',''),('bold','normal','-Bold'),
                                  ('normal','italic','-Italic' if family=='Text' else '-Oblique')]:
            yield f'@font-face{{font-family:{family};font-weight:{weight};font-style:{style};src:url({file}{tail}.ttf);}}'


def stylesheet(size):
    return '\n'.join(fonts())+f'''
    body{{font-family:Text; font-size:{size}pt; line-height:1.39; color:#1c2935;margin:0; padding:0;}}
    h1,h2,h3{{font-family:Lab;text-align:left;color:#172f43;line-height:1.18;}}
    h1{{font-size:26pt;letter-spacing:-0.6pt;margin:3pt 0 11pt;}}
    h2{{font-size:18pt;letter-spacing:-0.3pt;margin:1pt 0 14pt;}}
    h3{{font-size:12pt;color:#0f6a65;margin:13pt 0 5pt;}}
    p{{margin:0 0 7pt;}}
    strong{{color:#132d43;}}
    em{{color:#486174; font-size:9.2pt;}}
    blockquote{{margin:10pt 0;padding:8pt 11pt 1pt;background:#e9f5f2;border-left:2pt solid #0f6a65;color:#0d4d4a;}}
    table{{font-family:Lab;font-size:9pt;line-height:1.23;border-collapse:collapse;margin:7pt 0 10pt;width:100%;}}
    td,th{{padding:3.1pt 3.7pt;border-bottom:.55pt solid #c7d7da;}}
    th{{background-color:#17364c;color:#ffffff;font-weight:bold;}}
    tr.even td{{background-color:#f1f6f7;}}
    pre{{font-family:Cmd;line-height:1.5;background-color:#edf3f5;padding:8pt;margin:8pt 0 10pt;}}
    code{{font-family:Cmd;color:#17364c;font-size:9pt;}}
    a{{color:#0b655f;}}
    img{{width:100%;}}
    li{{margin:2pt 0 5pt;}}
    ol,ul{{padding-left:16pt;margin:5pt 0 9pt;}}
    sup,sub{{font-size:.76em;}}
    '''


def top_bottom(page,i):
    W,H=page.rect.width,page.rect.height
    def letter(x,y,t,size=9,color=GRAY,bold=False):
        page.insert_text((x,y),t,fontname='LABELB' if bold else 'LABEL',fontsize=size,color=color)
    page.insert_font(fontname='LABEL', fontfile=str(FONTS/'DejaVuSans.ttf'))
    page.insert_font(fontname='LABELB',fontfile=str(FONTS/'DejaVuSans-Bold.ttf'))
    for j,c in enumerate(['1965A3','F9C747','128169','C1454E']):
        page.draw_circle((54+j*10,34),3.4,color=None,fill=tuple(n/255 for n in bytes.fromhex(c)))
    letter(98,37,'4COLS   /   VERSUCH 23',8.4,BLUE,True)
    label=('EINLEITUNG' if i==0 else 'GRUNDLAGEN' if i<=5 else 'GEOMETRIE' if i<=8
           else 'ZÄHLUNG' if i<=12 else 'UNVERMEIDBARKEIT' if i<=16 else 'ANHANG')
    topright=pdf.Font(fontfile=str(FONTS/'DejaVuSans-Bold.ttf'))
    letter(W-51-topright.text_length(label,fontsize=8.4),37,label,8.4,TEAL,True)
    page.draw_line((51,49),(W-51,49),color=LINE,width=.75)
    page.draw_line((51,H-46),(W-51,H-46),color=LINE,width=.75)
    letter(51,H-28,'Vier Farben durch lokale Zählung',8.5,GRAY,False)
    letter(W-100,H-28,f'{i+1:02d}   /   20',8.5,TEAL,True)


def printversion():
    doc=pdf.open()
    archive=pdf.Archive()
    archive.add(str(FONTS))
    archive.add(str(BOOK))
    toc=[]
    for i,title,text in content():
        page=doc.new_page(width=595.27,height=841.89)
        top_bottom(page,i)
        def rows(m):
            rows.idx+=1
            return '<tr class="even">' if rows.idx%2==1 else '<tr>'
        rows.idx=0
        text=re.sub('<tr>',rows,text)
        text=text.replace('ᵢ','<sub>i</sub>').replace('ⱼ','<sub>j</sub>')
        for j in range(10):
            text=text.replace(chr(0x2080+j),f'<sub>{j}</sub>')
        text=text.replace('</sub><sub>','')
        rect=pdf.Rect(51,67,544.27,782)
        size = 10.55 if i else 11.1
        spare,scale=page.insert_htmlbox(rect,text,css=stylesheet(size),archive=archive,scale_low=.68)
        if spare<0:raise ValueError((i,spare,scale))
        print(f'{i:2}  {spare:6.1f}  {scale:.3f}  {title}')
        toc.append([1,title,i+1])
    doc.set_toc(toc)
    doc.set_metadata({'title':'Vier Farben durch lokale Zählung','author':'4cols · V23',
                      'subject':'Ein rechnergestützter Beweis des Vierfarbensatzes',
                      'keywords':'Vierfarbensatz, Kempe, Graphentheorie'})
    doc.subset_fonts()
    doc.save(str(BOOK/'Vierfarbenbeweis.pdf'),garbage=4,deflate=True,clean=True,no_new_id=True)
    doc.close()


def webversion():
    style=(ROOT/'src/v23_druck.css').read_text()
    nav=[]
    panels=[]
    for i,title,text in content():
        anchor=f's{i}'
        short=re.sub(r'^\d+\. ','',title)
        nav.append(f'<a href="#{anchor}"><span>{i:02d}</span>{html.escape(short)}</a>')
        def inline(m):
            src=m[1]
            image=base64.b64encode((BOOK/src).read_bytes()).decode()
            return f'src="data:image/svg+xml;base64,{image}"'
        text=re.sub(r'src="(grafik/[^"]+)"',inline,text)
        text=text.replace('<table>','<div class="grid"><table>').replace('</table>','</table></div>')
        if i==1:
            text+='\n'+(ROOT/'src/v23_beispiel.html').read_text()
        panels.append(f'<section id="{anchor}">{text}</section>')
    markup=f'''<!doctype html>
<html lang="de-CH"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Vier Farben durch lokale Zählung · 4cols</title>
<style>{style}</style></head><body>
<header><div><a href="https://thepmm.github.io/4cols/" class="logo" aria-label="4cols, zur Projektseite"><i></i><i></i><i></i><i></i><strong>4COLS</strong> / VERSUCH 23</a>
<div class="links"><a href="#demo">Beispiel</a><a href="Vierfarbenbeweis.pdf">PDF</a><a href="#s18">Nachprüfen</a></div></div></header>
<div id="seite"><aside><details open><summary>Inhalt</summary>
<nav>{"".join(nav)}</nav></details></aside>
<main>{"".join(panels)}</main></div>
<script>
const details=document.querySelector('aside details');
if(matchMedia('(max-width: 900px)').matches) details.open=false;
const navlinks=[...document.querySelectorAll('nav a')], areas=[...document.querySelectorAll('main section')];
const spy=()=>{{
 let index=0;
 areas.forEach((s,i)=>{{if(s.getBoundingClientRect().top<=130)index=i}});
 navlinks.forEach((a,i)=>{{if(i===index)a.setAttribute('aria-current','location');else a.removeAttribute('aria-current')}});
}};
addEventListener('scroll',spy,{{passive:true}});spy();
</script></body></html>'''
    (BOOK/'index.html').write_text(markup)


if __name__=='__main__':
    if '--web' not in sys.argv:printversion()
    if '--pdf' not in sys.argv:webversion()
