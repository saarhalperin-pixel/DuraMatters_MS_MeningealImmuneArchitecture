"""Build the approved Histology page from its template and image catalogue."""
import json
import re
from html import escape
from pathlib import Path

site = Path(__file__).resolve().parents[1]
template = (site / 'source/microscopy.template.html').read_text()
rows = json.loads((site / 'microscopy.json').read_text())['images']
cards = iter(rows)

def sync_card(match):
    row = next(cards)
    card = match[0]
    assert f'data-photo="{row["id"]}"' in card
    card = re.sub(r'<img src="[^"]+"', f'<img src="{escape(row["thumbnail"])}"', card, count=1)
    return re.sub(r'<p class="field-caption">.*?</p>',
                  f'<p class="field-caption">{escape(row["caption"])}</p>', card, count=1, flags=re.S)

page, count = re.subn(r'<article class="field-card">.*?</article>', sync_card, template, flags=re.S)
assert count == len(rows)
encoded = json.dumps(rows, ensure_ascii=False).replace('<', chr(92) + 'u003c')
(site / 'microscopy.html').write_text(page.replace('ATLAS_ROWS', encoded))
