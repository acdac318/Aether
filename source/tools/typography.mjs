import {readFileSync} from 'node:fs';

// Google Fonts, Google Sans variable normal, Latin subset. No remote fonts at runtime.
// https://fonts.googleapis.com/css2?family=Google+Sans:wght@400..700&display=swap
// https://fonts.gstatic.com/s/googlesans/v77/4UasrENHsxJlGDuGo1OIlJfC6l_24rlCK1Yo_Iqcsih3SAyH6cAwhX9RPjIUvQ.woff2
const file=name=>readFileSync(new URL('../art/google-sans-'+name,import.meta.url));
const latin=file('latin.woff2');
// Japanese glyphs from the JP build of Source Han Sans Heavy. The OFL
// subset uses a distinct internal name. Latin keeps the Google Sans metrics.
const jp=name=>readFileSync(new URL('../art/heading-jp'+name,import.meta.url));
const jpFont=jp('.woff2');
if(latin.toString('ascii',0,4)!=='wOF2')throw Error('Invalid Google Sans font');
const license=file('OFL.txt').toString('utf8').replaceAll('\r\n','\n');
export const googleSans=`/* ${jp('-OFL.txt').toString('utf8')} */
@font-face{font-family:'Aether JP Display';font-style:normal;font-weight:400 900;font-display:swap;unicode-range:U+3000-9FFF,U+F900-FAFF,U+FF00-FFEF;src:url(data:font/woff2;base64,${jpFont.toString('base64')}) format('woff2')}
html:lang(ja) :is(h1,h2,h3,.intro .btn,.researchLinks a,.ovIndex a,.hu-card strong,.hu-title,.dbName){font-family:'Aether JP Display','Google Sans',system-ui,sans-serif;font-synthesis:none}
/* ${license} */
@font-face{font-family:'Google Sans';font-style:normal;font-weight:400 700;font-display:swap;src:url(data:font/woff2;base64,${latin.toString('base64')}) format('woff2')}
`;
