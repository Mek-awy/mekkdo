"""Last touches on a built font.  python sources/finish.py fonts/variable/*.ttf fonts/webfonts/*.woff2

- marks as overlapping only the glyphs that do overlap (overlaps.txt), so the others render at full quality
- adds an identity avar table: the axes run straight between their ends
"""
import os
import sys

from fontTools.ttLib import TTFont, newTable

HERE = os.path.dirname(os.path.abspath(__file__))
OVERLAPS = set(open(os.path.join(HERE, "overlaps.txt"), encoding="utf-8").read().split())

for path in sys.argv[1:]:
    font = TTFont(path, recalcTimestamp=False)
    for name in font.getGlyphOrder():
        glyph = font["glyf"][name]
        if glyph.numberOfContours > 0:
            glyph.flags[0] = glyph.flags[0] & ~0x40 | (0x40 if name in OVERLAPS else 0)
        elif glyph.isComposite():
            part = glyph.components[0]
            part.flags = part.flags & ~0x400 | (0x400 if name in OVERLAPS else 0)
    if "avar" not in font:
        avar = font["avar"] = newTable("avar")
        avar.majorVersion, avar.minorVersion = 1, 0
        avar.segments = {a.axisTag: {-1.0: -1.0, 0.0: 0.0, 1.0: 1.0} for a in font["fvar"].axes}
    font.save(path)
    print("finished", path)
