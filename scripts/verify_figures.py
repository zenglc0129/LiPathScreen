"""Verify the complete graphic set and the source data used for its plotted examples."""
from pathlib import Path
from PIL import Image
import csv,hashlib
import pymupdf as fitz
root=Path('paper/figures')
for name in ('fig1_protocol','fig2_retention','fig3_paired','Fig4_mechanisms','FigS1_paired_profiles'):
    for ext in ['svg','png','pdf']:
        assert (root/(name+'.'+ext)).stat().st_size>5000
    with Image.open(root/(name+'.png')) as im:
        assert im.width>3800 and im.info['dpi'][0]>599
        im.verify()
    with fitz.open(root/(name+'.pdf')) as doc:
        page=doc[0];assert len(doc)==1 and not page.get_images() and len(page.get_drawings())>10
        for b in page.get_text('blocks'):
            assert min(b[0],b[1])>=-1 and b[2]<=page.rect.width+1 and b[3]<=page.rect.height+1,(name,b[:4])
        texts=page.get_text()
        if name.startswith('FigS1'):assert all(f'P{i:02d}' in texts for i in range(1,8))
        if name.startswith('Fig4'):assert all(s in texts for s in ['P03','P05','11 contacts'])
        print(name,round(page.rect.height/72,2),'inches, vector PDF and 600 dpi PNG')
with Path('evidence/dev_low_spread_physics.csv').open(encoding='utf8') as f:
    a=list(csv.DictReader(f))
assert sum(float(r['B_s'])<.001 for r in a)==3 and sum(float(r['B_dmin'])<1 for r in a)==11
print('PASS. Development panel limits, vector content, embedded text and case identifiers.')
