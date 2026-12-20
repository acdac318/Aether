"""Rebuild the offline JP heading subset (fonttools + brotli). Run from project root."""
from pathlib import Path
import sys
from fontTools import subset
from fontTools.ttLib import TTFont

font=TTFont(sys.argv[1],recalcTimestamp=False)
if font['name'].getDebugName(6)!='SourceHanSans-Heavy':
    raise ValueError('Use the Japanese Source Han Sans Heavy OTF')
texts=[p.read_text(encoding='utf-8') for p in (*Path('tools').glob('*.mjs'),
    *Path('tools').glob('*.js'),*Path('tools').glob('*.json'),Path('docs/package-locales.json'),
    *Path('src').glob('tutorial*.js'))]
letters={ord(c) for text in texts for c in text if 0x3000<=ord(c)<=0x9fff or 0xf900<=ord(c)<=0xfaff or 0xff00<=ord(c)<=0xffef}
opts=subset.Options()
opts.layout_features=[]
opts.drop_tables.extend(['BASE','VORG','vhea','vmtx'])
s=subset.Subsetter(options=opts)
s.populate(unicodes=letters)
s.subset(font)
# The modified subset must have its own primary name under the OFL.
for record in font['name'].names:
    if record.nameID in (1,3,4,6,16,18,21,25):
        record.string=('AetherJPDisplay-Heavy' if record.nameID==6 else 'Aether JP Display Heavy').encode(record.getEncoding())
cff=font['CFF '].cff
cff.fontNames[0]='AetherJPDisplay-Heavy'
cff.topDictIndex[0].FamilyName='Aether JP Display Heavy'
cff.topDictIndex[0].FullName='Aether JP Display Heavy'
font.flavor='woff2'
font.save('art/heading-jp.woff2')
print('JP display',len(font.getBestCmap()),'characters')
