"""Add a current manuscript navigation slide to the two existing historical decks."""
from pathlib import Path
from pptx import Presentation
from pptx.util import Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from style import ROOT,HOME
from synchronize import backup
from prepare import dump

TITLE='2026-12-14 · Current manuscript figure index'
FIGURES=[('Fig1 · Atlas (A–K)',
    'A  Atlas workflow\nB–C  General-state UMAPs\nD–E  Tissue UMAPs\nF–G  Tissue / age coverage\nH–I  Canonical markers\nJ–K  Atlas vs external sample proportions',
    ROOT/'F1_StromalAtlas/results/fig1_20261103_v2/Fig1_StromalAtlas_main.pdf','#9BCFC1'),
    ('Fig2 · Clock (A–F)',
    'A  Four-step / 14-model workflow\nB–C  Fixed-K R² / MAE\nD–E  Final-source training fits\nF  Moved old Fig3A benchmark\n\nOld D MAD heatmap retired',
    ROOT/'F2_ModelPerformance/Fig2_StromalClock_ModelPerformance.pdf','#A4C4D1'),
    ('Fig3 · Biology (A–E)',
    'A–B  Stable-feature counts\nC  Rerun overall canonical ORA\nD  TF shared / lineage candidates\nE  TF–target context GRN\n\nOld AgingSets panel: supplement',
    ROOT/'F3_ds_analysis/F3_figure/Fig3.pdf','#B9A0CF')]

def textbox(slide,x,y,w,h,text,size=18,bold=False,color='#293B46'):
    sh=slide.shapes.add_textbox(int(x),int(y),int(w),int(h));tf=sh.text_frame;tf.word_wrap=True
    for i,line in enumerate(text.split('\n')):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph();p.text=line
        p.font.name='Arial';p.font.size=Pt(size);p.font.bold=bold;p.font.color.rgb=RGBColor.from_string(color.lstrip('#'));p.space_after=Pt(7)
    return sh

def add_index(prs,historical=False):
    # Idempotent: refresh only this task's own index slide.
    for i in range(len(prs.slides)-1,-1,-1):
        if any(getattr(sh,'text','').strip()==TITLE for sh in prs.slides[i].shapes):
            sid=prs.slides._sldIdLst[i];prs.part.drop_rel(sid.rId);prs.slides._sldIdLst.remove(sid)
    slide=prs.slides.add_slide(prs.slide_layouts[6]);W,H=prs.slide_width,prs.slide_height
    textbox(slide,.035*W,.035*H,.93*W,.11*H,TITLE,25,True)
    textbox(slide,.04*W,.15*H,.92*W,.10*H,'Unified palettes · sample-level composition · 15,326 canonical ORA tests · 724 / 375 stable features',14)
    for i,(title,body,path,color) in enumerate(FIGURES):
        x=(.04+i*.32)*W;y=.29*H;w=.29*W;h=.49*H
        sh=slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE,int(x),int(y),int(w),int(h));sh.fill.solid();sh.fill.fore_color.rgb=RGBColor.from_string(color.lstrip('#'));sh.line.fill.background()
        textbox(slide,x+.015*W,y+.018*H,w-.03*W,.07*H,title,19,True)
        textbox(slide,x+.015*W,y+.11*H,w-.03*W,.34*H,body,14)
        link=textbox(slide,x+.01*W,.805*H,w,.05*H,'Open current '+title.split(' ·')[0]+' PDF',13,True)
        link.text_frame.paragraphs[0].runs[0].hyperlink.address=str(path)
    note='Original 2026-11-19 slides are historical analyses; old counts, labels and results are retained as dated records.' if historical else 'Current methods, scientific limits and exact new/old panel mapping: Paper_Figure_Redistribution/README.md and panel_mapping.md.'
    textbox(slide,.04*W,.89*H,.92*W,.075*H,note,12)
    # Place the new navigation slide first, retaining the original ordering afterwards.
    sid=prs.slides._sldIdLst[-1];prs.slides._sldIdLst.remove(sid);prs.slides._sldIdLst.insert(0,sid)

def main():
    records=[]
    for path in [ROOT/'F3_ds_analysis/TabulaStromal_F3_Downstream_Results_20261119.pptx',
                 ROOT/'F3_ds_analysis/2026_Nat Aging_HAECA/stromal_ECM_20261118/Stromal_ECM_Figure_Guide_20261119.pptx']:
        backup(path);prs=Presentation(path);before=len(prs.slides);add_index(prs,True);prs.save(path)
        verified=Presentation(path);assert any(getattr(s,'text','')==TITLE for s in verified.slides[0].shapes)
        records.append(dict(path=str(path),slides_before=before,slides_after=len(verified.slides),change='Current panel navigation prepended; original historical results unchanged'))
    prs=Presentation();prs.slide_width=12192000;prs.slide_height=6858000;add_index(prs)
    prs.save(HOME/'TabulaStromal_current_panel_index.pptx')
    dump(records,HOME/'ppt_index_update.json');print('Two existing PPT indexes synchronized; original decks backed up',flush=True)

if __name__=='__main__':main()
