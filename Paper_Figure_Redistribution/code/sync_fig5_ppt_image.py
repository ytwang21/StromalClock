"""Replace only the Fig5 picture in the existing five-figure presentation."""
from pathlib import Path
import hashlib
import json
import zipfile
from pptx import Presentation
from pptx.util import Inches
from pptx.enum.shapes import MSO_SHAPE_TYPE
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
BASE = Path(__file__).resolve().parents[1]
PPT = BASE / 'TabulaStromal_Figure.pptx'
IMAGE = BASE / 'Main_Fig/Fig5/Fig5.png'

def main():
    with zipfile.ZipFile(PPT) as z:
        protected = {name: z.read(name) for name in z.namelist()
                     if name.endswith('.xml') and (
                         name.startswith('ppt/notesSlides/notesSlide') or
                         (name.startswith('ppt/slides/slide') and name != 'ppt/slides/slide5.xml'))}
    prs = Presentation(PPT)
    assert len(prs.slides) == 5
    slide = prs.slides[4]
    captions_before = [sh.text for sh in slide.shapes if sh.has_text_frame]
    pics = [sh for sh in slide.shapes if sh.shape_type == MSO_SHAPE_TYPE.PICTURE]
    assert len(pics) == 1
    pic = pics[0]
    _, new_rid = slide.part.get_or_add_image_part(str(IMAGE))
    old_rid = pic._pic.blipFill.blip.rEmbed
    pic._pic.blipFill.blip.rEmbed = new_rid
    if old_rid != new_rid:
        slide.part.drop_rel(old_rid)
    with Image.open(IMAGE) as im:
        iw, ih = im.size
    if (prs.slide_width, prs.slide_height) in [(Inches(12), Inches(9)), (Inches(9), Inches(15))]:
        from build_figure_legend_ppt import LAYOUTS
        bx, by, bw, bh = LAYOUTS[5]['image']
    else:
        bx, by, bw, bh = .4, 1.02, 10.15, 9.70
    scale = min(bw / iw, bh / ih)
    w, h = iw * scale, ih * scale
    pic.left, pic.top = Inches(bx + (bw-w)/2), Inches(by + (bh-h)/2)
    pic.width, pic.height = Inches(w), Inches(h)
    temp = PPT.with_name('.TabulaStromal_Figure.updated.pptx')
    prs.save(temp)
    with zipfile.ZipFile(temp) as z:
        assert z.testzip() is None
        assert all(z.read(n) == data for n, data in protected.items())
        source_hash = hashlib.sha256(IMAGE.read_bytes()).hexdigest()
        assert source_hash in {hashlib.sha256(z.read(n)).hexdigest()
                               for n in z.namelist() if n.startswith('ppt/media/')}
    check = Presentation(temp)
    assert captions_before == [sh.text for sh in check.slides[4].shapes if sh.has_text_frame]
    temp.replace(PPT)
    print(json.dumps(dict(output=str(PPT), Fig5_image=str(IMAGE),
                          other_slides_and_all_notes_unchanged=True,
                          editable_Fig5_legend_preserved=True), ensure_ascii=False))

if __name__ == '__main__':
    main()
