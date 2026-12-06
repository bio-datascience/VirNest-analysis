"""Enlarge the text labels of the BioRender export of Fig. 1 (drawings untouched).

Labels x1.25 (min 9.5 pt at the 13.3 in page), panel letters x1.3, Arial; formula images are
enlarged with their label group; "Unifrac" -> "UniFrac"; "<=" -> "<" (the package links contigs
at distance < t).  Usage: python enlarge_fig1_text.py IN.pdf OUT.pdf ARIAL.ttf
"""
import sys
import fitz

SRC, OUT, FONTFILE = sys.argv[1:4]
K, MIN_SIZE, LETTER_K = 1.25, 9.5, 1.3
FONT = fitz.Font(fontfile=FONTFILE)
doc = fitz.open(SRC); page = doc[0]


def fix(text):
    return text.replace('Unifrac', 'UniFrac').replace('≤', '<')


def clean_specks(png_bytes, edge=0.12, max_frac=0.004):
    """Paint white the tiny ink specks touching the top or bottom edge of a formula image
    (BioRender export artefacts, hidden in the original PDF); glyphs are far larger and kept."""
    import io
    import numpy as np
    from PIL import Image
    from scipy import ndimage
    im = Image.open(io.BytesIO(png_bytes)); mode = im.mode
    a = np.array(im.convert('RGB')); ink = 255 - a.min(axis=2).astype(int)
    lab, _ = ndimage.label(ink > 60)
    h = a.shape[0]
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        size = (lab[sl] == i).sum()
        near_edge = sl[0].start < edge * h or sl[0].stop > (1 - edge) * h
        if near_edge and size < max_frac * ink.size and (sl[0].stop - sl[0].start) < 0.15 * h:
            a[ndimage.binary_dilation(lab == i, iterations=1)] = 255
    buf = io.BytesIO(); Image.fromarray(a).convert(mode if mode in ('RGB', 'L') else 'RGB').save(buf, format='PNG')
    return buf.getvalue()

segs = []
for b in page.get_text('rawdict')['blocks']:
    for line in b.get('lines', []):
        if abs(line['dir'][0] - 1) > 1e-3:           # rotated text ("sample"): untouched
            continue
        for s in line['spans']:
            chars = s['chars']; i = 0
            while i < len(chars):
                if chars[i]['c'] == ' ':
                    i += 1; continue
                j = i
                while j < len(chars) and not (chars[j]['c'] == ' ' and (j + 1 == len(chars) or chars[j + 1]['c'] == ' ')):
                    j += 1
                txt = ''.join(c['c'] for c in chars[i:j]).rstrip()
                if txt:
                    segs.append(dict(kind='text', text=fix(txt), size=s['size'], color=s['color'],
                                     x0=chars[i]['bbox'][0], x1=max(c['bbox'][2] for c in chars[i:j]),
                                     y=chars[i]['origin'][1], top=min(c['bbox'][1] for c in chars[i:j]),
                                     bot=max(c['bbox'][3] for c in chars[i:j]),
                                     rects=[fitz.Rect(c['bbox']) for c in chars[i:j]]))
                i = j
imgs = []
for info in page.get_image_info(xrefs=True):
    r = fitz.Rect(info['bbox'])
    if r.height < 30 and info['xref']:
        ex = doc.extract_image(info['xref'])
        mask = doc.extract_image(ex['smask'])['image'] if ex.get('smask') else None
        ex['image'] = clean_specks(ex['image'])
        imgs.append(dict(kind='img', stream=ex['image'], mask=mask, x0=r.x0, x1=r.x1, top=r.y0, bot=r.y1, rect=r))
els = segs + imgs
small = lambda e: e['kind'] == 'text' and e['size'] <= 6

groups = []
for e in sorted(els, key=lambda e: e['x0']):
    tgt = None
    for g in groups:
        gt = min(x['top'] for x in g); gb = max(x['bot'] for x in g)
        gx0 = min(x['x0'] for x in g); gx1 = max(x['x1'] for x in g)
        ov = min(gb, e['bot']) - max(gt, e['top'])
        if (ov > -2 and -4 < e['x0'] - gx1 < 9) or (small(e) and ov > -6 and gx0 - 2 <= e['x0'] <= gx1 + 4):
            tgt = g; break
    (tgt.append(e) if tgt else groups.append([e]))
letters = [s for s in segs if s['size'] >= 13.5 and len(s['text']) == 1]


def free_space(g):
    gt = min(x['top'] for x in g); gb = max(x['bot'] for x in g)
    gx0 = min(x['x0'] for x in g); gx1 = max(x['x1'] for x in g)
    left = right = 1e9
    for e in els:
        if e in g or min(gb, e['bot']) - max(gt, e['top']) < 0:
            continue
        if e['x1'] <= gx0: left = min(left, gx0 - e['x1'])
        if e['x0'] >= gx1: right = min(right, e['x0'] - gx1)
    return left, right


def anchor_of(g, grow):
    texts = [e for e in g if e['kind'] == 'text']
    t0 = min(g, key=lambda e: e['x0'])
    if texts:
        if len(g) == 1 and t0 in letters: return 'left'
        if any(abs(l['y'] - texts[0]['y']) < 4 and 0 < t0['x0'] - l['x1'] < 70 for l in letters): return 'left'
        if texts[0]['top'] < 70: return 'left'
        if any(t['text'] in ('present', 'absent', 'Edges') or t['text'].startswith('<') for t in texts): return 'left'
    left, right = free_space(g)
    if right < grow / 2 + 4 and left > grow + 4: return 'right'
    if left < grow / 2 + 4 and right > grow + 4: return 'left'
    return 'center'


for s in segs:
    for r in s['rects']: page.add_redact_annot(r)
page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE)
for im in imgs: page.add_redact_annot(im['rect'] + (1, 1, -1, -1))
page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_REMOVE, graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                      text=fitz.PDF_REDACT_TEXT_NONE)


def colour(c):
    return ((c >> 16) & 255) / 255, ((c >> 8) & 255) / 255, (c & 255) / 255


for g in groups:
    g.sort(key=lambda e: e['x0'])
    texts = [e for e in g if e['kind'] == 'text' and not small(e)] or [e for e in g if e['kind'] == 'text']
    main = max(texts, key=lambda t: t['size']) if texts else None
    if main in letters and len(g) == 1: k = LETTER_K
    elif main and main['size'] > 6: k = max(K, MIN_SIZE / main['size'])
    else: k = K
    base = main['y'] if main and not small(main) else max(e['bot'] for e in g)
    gx0 = g[0]['x0']; lay = []
    for e in g:
        w = FONT.text_length(e['text'], fontsize=e['size'] * k) if e['kind'] == 'text' else (e['x1'] - e['x0']) * k
        lay.append([gx0 + (e['x0'] - gx0) * k, w])
    for i in range(1, len(lay)):
        if small(g[i]): continue
        prev = [j for j in range(i) if not small(g[j])]
        if not prev: continue
        prev_end = max(lay[j][0] + lay[j][1] for j in prev)
        gap = (g[i]['x0'] - max(g[j]['x1'] for j in prev)) * k
        lay[i][0] = max(lay[i][0], prev_end + max(gap, 0))
    nx0 = min(x for x, w in lay); nx1 = max(x + w for x, w in lay)
    ox0, ox1 = g[0]['x0'], max(e['x1'] for e in g)
    a = anchor_of(g, (nx1 - nx0) - (ox1 - ox0))
    shift = 0 if a == 'left' else (ox1 - nx1 if a == 'right' else (ox0 + ox1) / 2 - (nx0 + nx1) / 2)
    for e, (x, w) in zip(g, lay):
        x += shift
        if e['kind'] == 'text':
            page.insert_text((x, base + (e['y'] - base) * k), e['text'], fontsize=e['size'] * k,
                             fontname='arial', fontfile=FONTFILE, color=colour(e['color']))
        else:
            top = base + (e['top'] - base) * k
            page.insert_image(fitz.Rect(x, top, x + w, top + (e['bot'] - e['top']) * k),
                              stream=e['stream'], mask=e['mask'])
# Soft masks must name their colour space, or macOS (Preview, Quartz) drops the images.
for xref in range(1, doc.xref_length()):
    if doc.xref_get_key(xref, 'SMask')[0] == 'xref':
        m = int(doc.xref_get_key(xref, 'SMask')[1].split()[0])
        if doc.xref_get_key(m, 'ColorSpace')[0] != 'name':
            doc.xref_set_key(m, 'ColorSpace', '/DeviceGray')
doc.save(OUT, garbage=3, deflate=True)
print('saved', OUT)
