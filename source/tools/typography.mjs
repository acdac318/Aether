import {readFileSync} from 'node:fs';

// Google Fonts, Google Sans variable normal, Latin subset. No remote fonts at runtime.
// https://fonts.googleapis.com/css2?family=Google+Sans:wght@400..700&display=swap
// https://fonts.gstatic.com/s/googlesans/v77/4UasrENHsxJlGDuGo1OIlJfC6l_24rlCK1Yo_Iqcsih3SAyH6cAwhX9RPjIUvQ.woff2
const file=name=>readFileSync(new URL('../art/google-sans-'+name,import.meta.url));
const latin=file('latin.woff2');
if(latin.toString('ascii',0,4)!=='wOF2')throw Error('Invalid Google Sans font');
const license=file('OFL.txt').toString('utf8').replaceAll('\r\n','\n');
export const googleSans=`/* ${license} */
@font-face{font-family:'Google Sans';font-style:normal;font-weight:400 700;font-display:swap;src:url(data:font/woff2;base64,${latin.toString('base64')}) format('woff2')}
`;
