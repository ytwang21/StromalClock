#!/usr/bin/env python3
"""Rename the Fig2 workflow heading without changing any plot geometry."""
from pathlib import Path
import sys
import json
import hashlib
from collections import Counter
import numpy as np
from PIL import Image

import fitz

BASE=Path(__file__).resolve().parents[1]
PROJECT=BASE.parent
MAIN=BASE/'Main_Fig/Fig2'
OLD=PROJECT/'F2_ModelPerformance'
QA=Path('/tmp/fig2_stromalclock_brand_review')
QA.mkdir(exist_ok=True)
FONT=Path('/usr/share/fonts/urw-base35/NimbusRoman-BoldItalic.otf')
NATIVE_BOX=fitz.Rect(105,9,302,40)

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def brand_overlay():
    """Native workflow coordinates are 1008 × 750 points."""
    doc=fitz.open()
    page=doc.new_page(width=1008,height=750)
    page.draw_rect(NATIVE_BOX,color=None,fill=(1,1,1))
    page.insert_font(fontname='WorkflowBrand',fontfile=str(FONT))
    font=fitz.Font(fontfile=str(FONT))
    size=32
    x,y=108,35.5
    page.insert_text((x,y),'Stromal',fontname='WorkflowBrand',fontsize=size,color=(11/255,53/255,104/255))
    page.insert_text((x+font.text_length('Stromal',fontsize=size),y),'Clock',
                     fontname='WorkflowBrand',fontsize=size,color=(0,181/255,234/255))
    return doc

def apply_brand(page,overlay,origin=(0,0),scale=(1,1)):
    ox,oy=origin
    sx,sy=scale
    target=fitz.Rect(ox+NATIVE_BOX.x0*sx,oy+NATIVE_BOX.y0*sy,
                     ox+NATIVE_BOX.x1*sx,oy+NATIVE_BOX.y1*sy)
    page.show_pdf_page(target,overlay,0,clip=NATIVE_BOX,keep_proportion=False,overlay=True)
    return target

def patch_native_workflow(page):
    """Called by the workflow renderer after importing the old source artwork."""
    with brand_overlay() as overlay:
        return apply_brand(page,overlay)

def update_pdf(path,origin,scale,overlay):
    png=path.with_suffix('.png')
    with Image.open(png) as im:
        pixels=im.size
        dpi=round(im.info['dpi'][0])
    with fitz.open(path) as original:
        rect=list(original[0].rect)
        before_text=Counter(original[0].get_text().split())
        old_pix=original[0].get_pixmap(matrix=fitz.Matrix(1,1),alpha=False)
        before=np.frombuffer(old_pix.samples,dtype=np.uint8).reshape(old_pix.height,old_pix.width,3).copy()
        target=apply_brand(original[0],overlay,origin,scale)
        temp=QA/(path.parent.name+'_'+path.name)
        original.save(temp,garbage=4,deflate=True)
    with fitz.open(temp) as fresh:
        assert list(fresh[0].rect)==rect
        text=fresh[0].get_text()
        assert 'StromalClock' in text.replace('\n',''),(str(path),text[:150])
        assert not before_text-Counter(text.split()),'Existing vector text was removed'
        pix=fresh[0].get_pixmap(matrix=fitz.Matrix(1,1),alpha=False)
        after=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,3)
        diff=np.any(before!=after,axis=2)
        box=target+(-2,-2,2,2)
        outside=diff.copy()
        outside[max(0,int(np.floor(box.y0))):min(pix.height,int(np.ceil(box.y1))),
                max(0,int(np.floor(box.x0))):min(pix.width,int(np.ceil(box.x1)))]=False
        assert not outside.any(),('Pixels changed outside the title',str(path))
        # Save and render from a fresh document to retain all embedded artwork.
        fresh.save(path,garbage=4,deflate=True)
    with fitz.open(path) as fresh:
        pix=fresh[0].get_pixmap(matrix=fitz.Matrix(dpi/72,dpi/72),alpha=False)
        if (pix.width,pix.height)==pixels:
            pix.set_dpi(dpi,dpi)
            pix.save(png)
        else:
            assert abs(pix.width-pixels[0])<=3 and abs(pix.height-pixels[1])<=3
            # Preserve original Matplotlib rounding of the PNG canvas.
            image=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
            canvas=Image.new('RGB',pixels,'white')
            canvas.paste(image,(0,0))
            canvas.save(png,dpi=(dpi,dpi))
        clip=fitz.Rect(max(0,target.x0-55*scale[0]),max(0,target.y0-5*scale[1]),
                       min(fresh[0].rect.width,target.x1+10*scale[0]),target.y1+25*scale[1])
        fresh[0].get_pixmap(matrix=fitz.Matrix(3,3),clip=clip,alpha=False).save(QA/(path.parent.name+'_'+path.stem+'_header.png'))
    with Image.open(png) as im:assert im.size==pixels
    return dict(PDF=str(path),PNG=str(png),PDF_size_points=rect,PNG_pixels=pixels,DPI=dpi,
                changed_title_box_points=list(target),outside_title_pixels_unchanged=True)

def main():
    layout=json.loads((MAIN/'Fig2_StromalClock_ModelPerformance_layout.json').read_text())
    a=next(x for x in layout['panels'] if Path(x['panel_file']).name=='Fig2A_workflow')
    rect=fitz.Rect(a['box_pt'])
    sources={str(p):sha(p) for p in (OLD/'data').iterdir() if p.is_file()}
    benchmark=OLD/'benchmark/benchmark_external_validation_compact.pdf'
    benchmark_hashes={str(p):sha(p) for p in [benchmark,benchmark.with_suffix('.png')]}
    with fitz.open(benchmark) as d:
        assert 'TabulaStromal' not in d[0].get_text()
        assert len(d[0].get_images())==0
    jobs=[(MAIN/'panels/Fig2A_workflow.pdf',(0,0),(rect.width/1008,rect.height/750)),
          (MAIN/'Fig2_StromalClock_ModelPerformance.pdf',(rect.x0,rect.y0),(rect.width/1008,rect.height/750)),
          (OLD/'panels/Fig2A_workflow.pdf',(21.6,21.6),(954/1008,691.2/750)),
          (OLD/'Fig2_StromalClock_ModelPerformance.pdf',(28.8,13.2),(1108.8/1008,793.2/750))]
    result=[]
    with brand_overlay() as overlay:
        for path,origin,scale in jobs:
            result.append(update_pdf(path,origin,scale,overlay))
    assert all(sha(p)==v for p,v in sources.items())
    assert all(sha(p)==v for p,v in benchmark_hashes.items())
    report=dict(status='passed',brand='StromalClock',updated=result,
        scientific_sources_unchanged=len(sources),benchmark_inspected=True,
        benchmark_has_no_project_heading=True,benchmark_PDF_PNG_unchanged=True)
    (QA/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
