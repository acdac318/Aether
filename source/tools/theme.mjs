// Resolve literal UI colors to theme tokens at build time. Canvas geometry, export
// renderers, inline swatches, diagram palettes and SVG paths never pass through here.
const color=/#[a-f0-9]{3,8}\b|\b(?:white|black)\b/gi;
function mapped(literal,ink) {
  let hex=({white:'ffffff',black:'000000'})[literal]||literal.slice(1);
  if(hex.length<=4)hex=[...hex].map(c=>c+c).join('');
  const rgb=hex.slice(0,6).match(/../g).map(c=>parseInt(c,16));
  const high=Math.max(...rgb),low=Math.min(...rgb),alpha=hex.slice(6);
  const [r,g,b]=rgb;
  if(!ink&&alpha&&parseInt(alpha,16)<94)return literal;
  const tint=high-low;
  let target;
  if(ink){
    if(low>=208)return literal;
    if(tint>42)target=r>g*1.19&&r>b?'ffaba1':b>=g?'a9caff':'7ce2c2';
    else target=high<58?'eef1f5':high<100?'d3dbe5':high<152?'afbbc9':'a4afbb';
  }else{
    if(tint>22&&low<192||high<180)return literal;
    if(tint>16&&b>r+10)target='263a53';
    else if(tint>12&&r>b+10)target='462f33';
    else if(tint>14&&g>r)target='193f38';
    else target=low>=254?'20242b':low>=245?'252a32':low>=237?'292e36':low>=225?'323842':low>=205?'3f4853':'525f70';
  }
  return '#'+target+alpha;
}
export function paint(css) {
  const variables=new Map();
  const result=css.replace(/([^{;}]+)\{([^{}]+)\}/g,(all,selector,body)=>{
    if(/(?:\.ball\b|\.fieldDot|\.bgModes|\.orbSwatch|#stage\.plain|\.identity\b|\.molTitle\b|\.summary\b|#legend|#axes|#stage\.dark|\.playbar|\.palette|\.swatch|\.colorDot|\.elementDot|\.atomDot)/.test(selector))return all;
    const rules=body.replace(/(^|;)(\s*)(color|background(?:-color)?|border(?:-\w+)?|--(?:ink|muted|gray|field|soft|rail|slate))\s*:([^;]+)/g,(original,sep,space,key,value)=>{
      if(/url\(|gradient\(|var\(--sky/.test(value))return original;
      const ink=['color','--ink','--muted','--slate'].includes(key);
      const changed=value.replace(color,lit=>{
        const dark=mapped(lit,ink);
        if(dark===lit)return lit;
        const token='--ui-'+dark.slice(1);
        variables.set(token,dark);
        return 'var('+token+','+lit+')';
      });
      return sep+space+key+':'+changed;
    });
    return selector+'{'+rules+'}';
  });
  return result+'\n:root[data-theme="dark"]{'+[...variables].map(([k,v])=>k+':'+v).join(';')+'}\n';
}

