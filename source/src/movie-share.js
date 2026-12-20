// Use the very Blob produced by this Movie studio. Its object URL never
// leaves the tab. Only an explicit native Share can include the file itself.
globalThis.AetherMovieShare=save=>{
  if(location.protocol!=='https:'||document.documentElement.dataset.desktopLaunch||
      /^#(?:desktop|jobs=)/.test(location.hash))return;
  const studio=save.closest('#filmStudio');
  const open=document.createElement('button');
  open.type='button';open.className='btn';open.id='shareOpen';open.hidden=true;
  open.innerHTML='<span id="shareLabel"></span>';open.setAttribute('aria-haspopup','dialog');
  save.after(open);
  studio.insertAdjacentHTML('beforeend',shareMarkup);
  return installShare('https://acdac318.github.io/Aether/',shareLocales,
    id=>studio.querySelector('#'+id),()=>globalThis.interfaceLanguage||document.documentElement.lang);
};
