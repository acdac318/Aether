import {readFileSync} from 'node:fs';

const source=file=>readFileSync(new URL(file,import.meta.url),'utf8');
const atlas=source('../art/visitor-atlas.svg').trim();
export const publicVisitorMarkup=`
<section id="publicVisitors" hidden aria-labelledby="pvHeading">
  <header class="pvHeading">
    <h2 id="pvHeading"></h2>
    <p><span class="pvSince"></span><time dir="ltr" datetime="2026-12-20">2026/12/20</time></p>
  </header>
  <figure class="pvMap">
    <div class="pvScale" aria-hidden="true" hidden><span>1</span><i></i><span></span></div>
    <div class="pvTip" hidden></div>
  </figure>
  <div class="pvSummary">
    <div class="pvDonut">
      <svg class="pvRing" viewBox="0 0 100 100" role="group" aria-labelledby="pvHeading"></svg>
      <div class="pvCenter"><span></span><strong dir="ltr"></strong></div>
      <div class="pvTip pvRingTip" hidden></div>
    </div>
    <ol class="pvList"></ol>
  </div>
</section>`;
export const publicVisitorCSS=source('public-visitors.css');
export const publicVisitorJS='const visitorMapSVG='+JSON.stringify(atlas).replaceAll('<','\\u003c')+';\n'+source('public-visitors.js');
