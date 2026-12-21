// Reuse the audited CLI renderer and plot coordinates without bundling Node or zlib.
// Fail the build if either implementation moves instead of silently losing an export.
import {readFileSync} from 'node:fs';
function body(file,from,to){
  const s=readFileSync(new URL('../bridge/'+file,import.meta.url),'utf8');
  const i=s.indexOf(from),j=s.indexOf(to,i);
  if(i<0||j<i)throw Error('Update the shared figure adapter for '+file);
  return s.slice(i,j);
}
export const browserOrbital=';globalThis.renderOrbitalRGBA=(()=>{\n'+
  body('orbital-figure.cjs','const dot=','module.exports=renderHomo')
    .replace('result.orbitals.filter(o=>o.occupation>0)','result.orbitals')
    .replace('Buffer.alloc((width*4+1)*height)','new Uint8ClampedArray(width*4*height)')
    .replace('(width*4+1)*py+1+px*4','(width*py+px)*4')
    .replace('png:encode(width,height,pixels)','pixels')+
  '\nreturn renderHomo;})();\n';
if(/Buffer|encode\(|width\*4\+1/.test(browserOrbital))throw Error('Unexpected Node dependency in browser orbital renderer');
export const browserTrace=';globalThis.scfTraceSVG=function(energies){\n'+
  body('research-cli.cjs','const energies=r.energies,lo=','if(figuresOnly){')
    .replace('const energies=r.energies,lo=','const lo=')+
  '\nreturn figure;};\n';
