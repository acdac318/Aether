// Both native and compatibility decoders return a fresh zero-offset byte buffer.
// Keep self-contained: the offline guide also serializes this function into its popup.
function aetherResourceBytes(text){
  if(typeof Uint8Array.fromBase64==='function')return Uint8Array.fromBase64(text);
  const raw=atob(text),bytes=new Uint8Array(raw.length);
  for(let i=0;i<raw.length;i++)bytes[i]=raw.charCodeAt(i);
  return bytes;
}
