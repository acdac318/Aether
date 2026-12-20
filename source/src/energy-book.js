// Offline SpreadsheetML export. Charts bind to worksheet ranges, never to pixels.
// No VBA, external workbook relationships or user-supplied formulas.
;(()=>{
'use strict';
const main='http://schemas.openxmlformats.org/spreadsheetml/2006/main',draw='http://schemas.openxmlformats.org/drawingml/2006/',rel='http://schemas.openxmlformats.org/officeDocument/2006/relationships';
const head='<?xml version="1.0" encoding="UTF-8" standalone="yes"?>';
const esc=v=>String(v??'').replace(/[\x00-\x08\x0B\x0C\x0E-\x1F\uFFFE\uFFFF]/g,'').replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;').replaceAll("'",'&apos;');
const col=i=>(i>=26?col(Math.floor(i/26)-1):'')+String.fromCharCode(65+i%26);
const relations=arr=>'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+arr.map(([k,v],i)=>'<Relationship Id="rId'+(i+1)+'" Type="'+rel+'/'+k+'" Target="'+esc(v)+'"/>').join('')+'</Relationships>';
const styles='<styleSheet xmlns="'+main+'"><numFmts count="2"><numFmt numFmtId="164" formatCode="0.0000000000"/><numFmt numFmtId="165" formatCode="0.0000"/></numFmts><fonts count="4">'+
  ['1B2533','154FA3','FFFFFF','12243F'].map((c,i)=>'<font>'+(i>=2?'<b/>':'')+'<sz val="'+(i===3?14:10)+'"/><color rgb="FF'+c+'"/><name val="Calibri"/></font>').join('')+
  '</fonts><fills count="4"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'+['233856','EFF6FF'].map(x=>'<fill><patternFill patternType="solid"><fgColor rgb="FF'+x+'"/><bgColor indexed="64"/></patternFill></fill>').join('')+
  '</fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders><cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="7">'+
  [[0,0,0],[3,0,0],[2,2,0],[1,3,0],[0,0,165],[1,3,164],[0,0,164]].map(([font,fill,n])=>'<xf fontId="'+font+'" fillId="'+fill+'" borderId="0" numFmtId="'+n+'" xfId="0" applyFont="1" applyFill="1" applyNumberFormat="1" applyAlignment="1"><alignment vertical="center"/></xf>').join('')+
  '</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>';
const rich=(s,size)=>'<c:title><c:tx><c:rich><a:bodyPr/><a:lstStyle/><a:p><a:r><a:rPr lang="en-US" sz="'+size+'"/><a:t>'+esc(s)+'</a:t></a:r></a:p></c:rich></c:tx><c:overlay val="0"/></c:title>';
const ref=(expr,values)=>'<c:numRef><c:f>Data!'+expr+'</c:f><c:numCache><c:formatCode>General</c:formatCode><c:ptCount val="'+values.length+'"/>'+values.map((x,j)=>'<c:pt idx="'+j+'"><c:v>'+x+'</c:v></c:pt>').join('')+'</c:numCache></c:numRef>';
const attr=(k,v)=>'<c:'+k+' val="'+v+'"/>';
const rgb=x=>'<a:solidFill><a:srgbClr val="'+x+'"/></a:solidFill>';
function graph(name,series,unit,axis){
  const curve=series.map(({name,address,xr,yr,x,y,color='1B64CB',mark=false,dash=false,labels=false,placement='r'},i)=>{
    const title=address?'<c:strRef><c:f>Data!'+address+'</c:f><c:strCache><c:ptCount val="1"/><c:pt idx="0"><c:v>'+esc(name)+'</c:v></c:pt></c:strCache></c:strRef>':'<c:v>'+esc(name)+'</c:v>';
    return '<c:ser>'+attr('idx',i)+attr('order',i)+'<c:tx>'+title+'</c:tx><c:spPr><a:ln w="'+(dash?13000:30000)+'">'+rgb(color)+(dash?'<a:prstDash val="dash"/>':'')+'</a:ln></c:spPr><c:marker>'+attr('symbol',mark?'circle':'none')+(mark?attr('size',4):'')+'</c:marker>'+
      (labels?'<c:dLbls><c:dLbl>'+attr('idx',0)+attr('delete',1)+'</c:dLbl>'+attr('dLblPos',placement)+attr('showLegendKey',0)+attr('showVal',0)+attr('showCatName',0)+attr('showSerName',1)+'</c:dLbls>':'')+
      '<c:xVal>'+ref(xr,x)+'</c:xVal><c:yVal>'+ref(yr,y)+'</c:yVal>'+attr('smooth',0)+'</c:ser>';
  }).join('');
  const valueAxis=(h)=>'<c:valAx>'+attr('axId',h?10:20)+'<c:scaling>'+attr('orientation','minMax')+(h&&!axis?'<c:max val="1.4"/><c:min val="0"/>':'')+'</c:scaling>'+attr('delete',0)+attr('axPos',h?'b':'l')+
      (h?'':'<c:majorGridlines><c:spPr><a:ln w="7000">'+rgb('E4EAF0')+'</a:ln></c:spPr></c:majorGridlines>')+
      (h?axis?rich(axis,1050):'':rich(unit,1050))+'<c:numFmt formatCode="General" sourceLinked="0"/>'+attr('majorTickMark','none')+attr('minorTickMark','none')+attr('tickLblPos',h&&!axis?'none':'low')+attr('crossAx',h?20:10)+attr('crosses','min')+attr('crossBetween','midCat')+'</c:valAx>';
  return '<c:chartSpace xmlns:c="'+draw+'chart" xmlns:a="'+draw+'main" xmlns:r="'+rel+'"><c:chart>'+rich(name,1350)+'<c:plotArea><c:layout/><c:scatterChart>'+attr('scatterStyle','lineMarker')+attr('varyColors',0)+curve+attr('axId',10)+attr('axId',20)+'</c:scatterChart>'+valueAxis(true)+valueAxis(false)+'</c:plotArea>'+attr('plotVisOnly',0)+attr('dispBlanksAs','gap')+'</c:chart></c:chartSpace>';
}
const cell=(r,v,s=0,f='')=>{
  if(typeof v!=='string'&&v!=null&&!Number.isFinite(v))throw Error('Invalid field at '+r);
  return '<c r="'+r+'" s="'+s+'"'+(typeof v==='string'?' t="inlineStr"><is><t xml:space="preserve">'+esc(v)+'</t></is>':'>'+(f?'<f>'+esc(f)+'</f>':'')+(v==null?'':'<v>'+v+'</v>'))+'</c>';
};
function build({name,headers,rows,note='',style=()=>3,formula=()=>'',series=[],unit='',axis='',widths=[]}){
  if(!rows.length||rows.length>65536||headers.length>64||rows.some(a=>a.length!==headers.length))throw Error('Check table shape.');
  const file=FrameExport.archive(),add=(path,s)=>file.add(path,head+s),chart=series.length>0;
  const chartCol=Math.min(headers.length,6)+1;
  const override=(p,t)=>'<Override PartName="/xl/'+p+'.xml" ContentType="application/vnd.openxmlformats-officedocument.'+t+'+xml"/>';
  add('[Content_Types].xml','<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'+
    override('workbook','spreadsheetml.sheet.main')+override('styles','spreadsheetml.styles')+override('worksheets/sheet1','spreadsheetml.worksheet')+(chart?override('drawings/drawing1','drawing')+override('charts/chart1','drawingml.chart'):'')+'</Types>');
  add('_rels/.rels',relations([['officeDocument','xl/workbook.xml']]));
  add('xl/workbook.xml','<workbook xmlns="'+main+'" xmlns:r="'+rel+'"><sheets><sheet name="Data" sheetId="1" r:id="rId1"/></sheets><calcPr calcId="191029" calcMode="auto" fullCalcOnLoad="1"/></workbook>');
  add('xl/_rels/workbook.xml.rels',relations([['worksheet','worksheets/sheet1.xml'],['styles','styles.xml']]));
  add('xl/styles.xml',styles);
  const row=(i,h,s)=>'<row r="'+i+'" ht="'+h+'" customHeight="1">'+s+'</row>';
  const top=row(2,26,cell('A2',String(name),1))+row(3,20,cell('A3',note))+row(5,22,headers.map((v,j)=>cell(col(j)+'5',v,2)).join(''));
  const data=rows.map((a,i)=>row(i+6,18,a.map((x,j)=>cell(col(j)+(i+6),x,style(i,j),formula(i,j,i+6))).join(''))).join('');
  const cols=headers.map((h,i)=>'<col min="'+(i+1)+'" max="'+(i+1)+'" width="'+(widths[i]||Math.min(34,Math.max(16,h.length+4)))+'" customWidth="1"'+(chart&&i>=6?' hidden="1"':'')+'/>').join('');
  add('xl/worksheets/sheet1.xml','<worksheet xmlns="'+main+'" xmlns:r="'+rel+'"><sheetViews><sheetView showGridLines="0" workbookViewId="0"><pane ySplit="5" topLeftCell="A6" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews><sheetFormatPr defaultRowHeight="18"/><cols>'+cols+'</cols><sheetData>'+top+data+'</sheetData>'+(chart?'<drawing r:id="rId1"/>':'')+'</worksheet>');
  if(chart){
    add('xl/worksheets/_rels/sheet1.xml.rels',relations([['drawing','../drawings/drawing1.xml']]));
    add('xl/drawings/_rels/drawing1.xml.rels',relations([['chart','../charts/chart1.xml']]));
    add('xl/drawings/drawing1.xml','<xdr:wsDr xmlns:xdr="'+draw+'spreadsheetDrawing" xmlns:a="'+draw+'main" xmlns:c="'+draw+'chart" xmlns:r="'+rel+'"><xdr:oneCellAnchor><xdr:from><xdr:col>'+Math.max(chartCol,headers.length+1)+'</xdr:col><xdr:colOff>0</xdr:colOff><xdr:row>4</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:from><xdr:ext cx="6100000" cy="4700000"/><xdr:graphicFrame macro=""><xdr:nvGraphicFramePr><xdr:cNvPr id="2" name="Aether energy diagram"/><xdr:cNvGraphicFramePr/></xdr:nvGraphicFramePr><xdr:xfrm><a:off x="0" y="0"/><a:ext cx="6100000" cy="4700000"/></xdr:xfrm><a:graphic><a:graphicData uri="'+draw+'chart"><c:chart r:id="rId1"/></a:graphicData></a:graphic></xdr:graphicFrame><xdr:clientData/></xdr:oneCellAnchor></xdr:wsDr>');
    add('xl/charts/chart1.xml',graph(name,series,unit,axis));
  }
  return file.finish('application/vnd.openxmlformats-officedocument.spreadsheetml.sheet');
}
function profile({name,headers,rows,xCol,yCol,rawCol,unit='kJ/mol',labelCol}){
  if(xCol==null){xCol=headers.length;headers=[...headers,'Step'];rows=rows.map((row,i)=>[...row,i+1])}
  const delta=rawCol!=null&&unit==='kJ/mol';
  if(delta){
    if(!rows.every(r=>Number.isFinite(r[rawCol])))throw Error('Missing scan energies.');
    const low=Math.min(...rows.map(r=>r[rawCol]));
    rows=rows.map(row=>{let a=row.slice();a[yCol]=(a[rawCol]-low)*2625.49963948;return a});
  }
  if(!rows.every(r=>Number.isFinite(r[xCol])&&Number.isFinite(r[yCol])))throw Error('The plot requires finite coordinates.');
  const range=j=>'$'+col(j)+'$6:$'+col(j)+'$'+(5+rows.length);
  const series=[{name:headers[yCol],address:'$'+col(yCol)+'$5',xr:range(xCol),yr:range(yCol),x:rows.map(a=>a[xCol]),y:rows.map(a=>a[yCol]),mark:rows.length<101}];
  return build({name,headers,rows,series,unit,axis:headers[xCol],note:delta?'Aether    /    Edit the energies in Ha. The curve is relative to the minimum.':'Aether    /    Blue cells drive the chart.',
    formula:(_,j,r)=>j===yCol&&delta?'('+col(rawCol)+r+'-MIN('+range(rawCol)+'))*2625.49963948':'',
    style:(_,j)=>j===yCol&&delta?4:j===rawCol?5:3,widths:headers.map((h,j)=>j===rawCol?21:j===labelCol?15:15)});
}
function levels(name,levels,unit='eV',connect=false){
  if(!levels.length||levels.length>100)throw Error('Select 1–100 levels.');
  const rows=[],series=[];
  levels.forEach(({label,energy,occ,spin,x0,x1,color},i)=>{
    if(![energy,x0,x1].every(Number.isFinite))throw Error('Check level coordinates.');
    const r=i+6;
    rows.push([String(label),energy,occ??null,spin||'',x0,x1,energy,energy,x0,x1]);
    const ref=(c,d)=>'$'+c+'$'+r+':$'+d+'$'+r;
    if(connect&&i)series.push({name:'Path',x:[levels[i-1].x1,x0],y:[levels[i-1].energy,energy],xr:'$K$'+r+':$L$'+r,yr:'$M$'+r+':$N$'+r,dash:true,color:'8C97A9'});
    if(connect)rows[i].push(i?levels[i-1].x1:null,x0,i?levels[i-1].energy:null,energy);
    series.push({name:label,address:'$A$'+r,xr:ref('I','J'),yr:ref('G','H'),x:[x0,x1],y:[energy,energy],color:/^[\dA-Fa-f]{6}$/.test(color)?color:'175CCA',labels:levels.length<=16,placement:connect||levels[i].group>1?'t':'r'});
  });
  const headers=['Level','Energy · '+unit,'Occupation','Spin','Start','End','E left','E right','X left','X right'];
  if(connect)headers.push('Prev. end','Next start','Prev. E','Next E');
  return build({name,headers,rows,series,unit:'Energy / '+unit,axis:connect?'Reaction coordinate':'',
    widths:[20,17,13,10,9,9],note:'Aether    /    Edit the blue labels, energy and horizontal extent to update the chart.',
    formula:(i,j,r)=>j===6||j===7||j===13?'B'+r:j===8||j===11?'E'+r:j===9?'F'+r:j===10&&i?'F'+(r-1):j===12&&i?'B'+(r-1):'',
    style:(_,j)=>j===1?5:j===0||j===4||j===5?3:j===2||j===3?0:6});
}
globalThis.EnergyBook=Object.freeze({profile,levels,table:args=>{
  const {headers,rows}=args,e=headers.indexOf('energy_Ha'),d=headers.indexOf('delta_kJ_mol');
  if(e<0||d<0||!rows.every(r=>Number.isFinite(r[e])&&Number.isFinite(r[d])))return build(args);
  return build({...args,style:(_,j)=>j===e?5:j===d?4:3,note:'Edit energy_Ha to update relative energies in kJ/mol.',
    formula:(_,j,r)=>j===d?'('+col(e)+r+'-MIN($'+col(e)+'$6:$'+col(e)+'$'+(rows.length+5)+'))*2625.49963948':''});
}});
})();
