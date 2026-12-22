"""Rebuild the static atlas from the reviewed captions and template. Run python3 source/build.py."""
from pathlib import Path
from html import escape as e
import json
P=Path(__file__).resolve().parents[1]
a=json.loads((P/'gallery.json').read_text())
histology = json.loads((P / 'microscopy.json').read_text())['images']
groups=[('collection','01','Collection & anatomy','Collection, anatomical variation, transport, washing and division.'),('embedding','02','Tissue preparation','Tissue allocation, orientation, fresh-frozen and paraffin preparation.')]
def tile(r,featured=False):
 return f'<button class="photo-tile {"photo-tile--featured" if featured else ""}" type="button" data-photo="{r["id"]}" aria-label="Enlarge {r["id"]}: {e(r["title"],quote=True)}"><span class="photo-tile__image"><img src="{e(r["thumbnail"])}" width="{r["width"]}" height="{r["height"]}" alt="{e(r["caption"],quote=True)}" loading="{"eager" if featured else "lazy"}"><span class="photo-tile__expand" aria-hidden="true">↗</span></span><span class="photo-tile__caption"><strong>{e(r["title"])}</strong><span>{r["id"]}</span></span></button>'
covers=[('DM-029','collection','Collection & anatomy','From anatomical specimens to regional sampling.'),('DM-116','embedding','Tissue preparation','Orientation, preservation and sectioning.')]
highlights='<div class="gallery-highlights" aria-label="Image categories">'+''.join(f'<a class="category-cover" href="#{group}"><span class="category-cover__image"><img src="{next(r["src"] for r in a if r["id"]==identifier)}" alt="{e(title)}" loading="eager"></span><span class="category-cover__caption"><strong>{e(title)}</strong><span>{e(note)}</span><small>Explore category →</small></span></a>' for identifier,group,title,note in covers)+'</div>' 
jump='<div class="gallery-jump"><span>Explore the photographic record</span>'+''.join(f'<a href="#{g}"><span>{n}</span>{e(title)}<small>{sum(r["group"]==g for r in a)} images</small></a>' for g,n,title,note in groups)+'<a href="microscopy.html"><span>03</span>Immune-cell landscapes</a></div>'
galleries=''.join(f'<section class="gallery-section" id="{g}" aria-labelledby="{g}-title"><header><div><span class="eyebrow">{n} / Photographic record</span><h2 id="{g}-title">{e(title)}</h2><p>{e(note)}</p></div><span class="gallery-section__count">{sum(r["group"]==g for r in a)} images</span></header><div class="photo-grid">'+''.join(tile(r)for r in a if r['group']==g)+'</div></section>'for g,n,title,note in groups)
hero = next(row for row in a if row['group'] == 'staining')
staining_cover = (
    '<a id="staining" class="category-cover category-cover--staining" href="microscopy.html" '
    'aria-label="Explore immune-cell landscapes">'
    f'<span class="category-cover__image"><img src="{e(hero["src"])}" alt="{e(hero["caption"], quote=True)}" loading="eager"></span>'
    '<span class="category-cover__caption"><strong>Immune-cell landscapes</strong>'
    f'<span>{e(hero["caption"])}</span>' 
    '<small>Explore gallery →</small></span></a>'
)
highlights = highlights.rsplit('</div>', 1)[0] + staining_cover + '</div>'
gallery_count = sum(row['group'] in {g[0] for g in groups} for row in a) + len(histology)
s=(P/'source/index.template.html').read_text()
for token,value in {'COUNT':str(gallery_count),'HIGHLIGHTS':highlights,'JUMP':jump,'GALLERIES':galleries,'FALLBACK':' '.join(f'<a href="{r["src"]}">{r["id"]}</a>'for r in a),'DATA':json.dumps(a,ensure_ascii=False).replace('<',chr(92)+'u003c')}.items():s=s.replace('{{'+token+'}}',value)
(P/'index.html').write_text(s)
print(f'Built homepage for {gallery_count} gallery images')

import runpy
runpy.run_path(str(P/"source/build_microscopy.py"),run_name="__main__")
