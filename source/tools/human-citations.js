// The guide is cloned again on a language change. Use one delegated listener.
document.getElementById('illustrated').addEventListener('click',async event=>{
  const button=event.target.closest('.hu-copy');
  if(!button)return;
  const group=button.closest('.hu-source');
  const article=group.querySelector('.hu-paper');
  const value=article.textContent+'\n'+article.href;
  const manual=group.querySelector('.hu-manual');
  const field=manual.querySelector('textarea');
  button.dataset.original??=button.textContent;
  clearTimeout(button.feedback);
  button.textContent=button.dataset.original;
  try{
    await navigator.clipboard.writeText(value);
  }catch{
    // Local files and embedded views may not have clipboard permission.
    field.value=value;
    manual.hidden=false;
    field.focus({preventScroll:true});
    field.select();
    try{if(!document.execCommand('copy'))return}catch{return}
    button.focus({preventScroll:true});
  }
  manual.hidden=true;
  button.textContent=button.dataset.copied;
  button.feedback=setTimeout(()=>button.textContent=button.dataset.original,1800);
});
