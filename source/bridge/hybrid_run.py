"""Run an Aether active-space calculation. All defaults are local."""
import argparse
import csv
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
api=runpy.run_path(str(ROOT/'hybrid_sqd.py'))
read,save=api['read'],api['save']


def render(inputs,samples,sol,folder,location,control=None):
    packet=api['packet'](inputs,samples)
    if sol['packet']!=api['digest'](packet) or sol['source']!=samples['source']:
        raise ValueError('Wrong solver record')
    result=api['compare'](inputs,sol)
    m=inputs['model']
    row=m['rows'][0]
    source=samples['source']
    note={'Aer':'量子回路をPC上でシミュレーションしました。',
          'external':'外部から読み込んだ測定値です。装置の来歴は別途確認してください。',
          'Aer-readout':'IBM実機の接続と校正値を使い、PC上で測定をシミュレーションしました。実機での測定は行っていません。'}[source]
    route={'Aer':'Qiskit Aer','external':'Imported counts','Aer-readout':'Qiskit Aer · '+samples.get('device','IBM')}[source]
    runtime=location+(' · %.3f s'%sol['computeSeconds'] if location=='ROQUO' else '')
    info='同じ基底・活性空間での数値比較です。実験精度や量子優位性の判定には別の検証が必要です。'
    if control:
        if control['model']!=sol['model']:raise ValueError('Control does not match')
        diff=max(abs(x['steps'][-1]['energy']-y['energy']) for x,y in zip(control['rows'],result['rows']))
        info+=' 測定サンプルを使わず電子対から始めた対照計算と最終エネルギーの差は、最大 %.2e Ha でした。'%diff
    name=m.get('element','')+'₂' if 'element' in m else '分子'
    meta=dict(rows=result['rows'],bits=row['n']*2,name=name,steps=[s['steps'] for s in sol['rows']],
              note=note,route='Aether   /   '+route+'   →   '+location,runtime=runtime,control=info,
              method=m['basis'].upper()+' · CAS(%d,%d) · '%(2*row['pairs'],row['n'])+
              ('対称な読み出し誤差のみ。ゲート誤差、緩和、時間変動は含みません。校正 '+samples['calibration']+'。' if source=='Aer-readout' else '')+
              '時間は後処理のみ。回路準備・測定・待ち時間は含みません。')
    html=(ROOT/'hybrid_plot.html').read_text(encoding='utf8')
    (folder/'report.html').write_text(html.replace('__RESULT__',json.dumps(meta,allow_nan=False).replace('<','\\u003c')),encoding='utf8')
    with (folder/'energies.csv').open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=result['rows'][0].keys())
        writer.writeheader()
        writer.writerows(result['rows'])
    print('Max |SCI - CASCI| / Ha:',max(abs(r['delta_mHa']*.001) for r in result['rows']))
    print('Report:',folder/'report.html')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--job',type=Path,help='Aether geometry scan. Defaults to a seven-point N2 benchmark.')
    p.add_argument('--chem-python',default=sys.executable)
    src=p.add_mutually_exclusive_group()
    src.add_argument('--ibm-readout',metavar='ibm_DEVICE',help='Read calibration. No QPU run.')
    src.add_argument('--counts',type=Path,help='Measured Aether job with matching QASM and model ID')
    src.add_argument('--replay',type=Path,help='Directory containing previously computed model.json and samples.json')
    src.add_argument('--collect',action='store_true',help='Resume the existing ROQUO job only')
    p.add_argument('--measurement-dir',type=Path,help='Use original integrals and QASM when importing --counts')
    p.add_argument('--roquo',action='store_true',help='Submit one 4-core CPU job under your authorized allocation')
    a=p.parse_args()
    if bool(a.measurement_dir)!=bool(a.counts) or (a.counts and a.job):p.error('Supply --counts with --measurement-dir only')
    if a.collect and (a.roquo or a.job):p.error('Use --collect alone')
    if a.replay and a.job:p.error('A replay uses the original numerical input')
    creds={k:os.environ.pop(k) for k in ('IBM_QUANTUM_API_KEY','IBM_QUANTUM_CRN') if k in os.environ}
    # Only the IBM read-only SDK process receives these two variables.
    for k in list(os.environ):
        if k.startswith(('QISKIT_IBM_', 'IBM_QUANTUM_')):os.environ.pop(k)
    root=a.out.resolve()
    root.mkdir(parents=True,exist_ok=a.collect)
    model=root/'model.json'
    samples=root/'samples.json'
    packet=root/'packet.json'
    solution=root/'solution.json'
    if not a.collect:
        if a.counts:
            original=read(a.measurement_dir/model.name)
            job=read(a.measurement_dir/'measurement.json')
            if api['digest'](original['model'])!=job['model']:raise ValueError('Wrong measurement model')
            save(model,original)
            save(samples,api['external'](job,read(a.counts)))
        elif a.replay:
            save(model,read(a.replay/model.name))
            save(samples,read(a.replay/samples.name))
        else:
            settings=read(a.job) if a.job else {'shots':8192}
            prep=['job',str(a.job)] if a.job else ['prepare']
            subprocess.run([a.chem_python,'-I','-B',str(ROOT/'hybrid_sqd.py'),*prep,str(model)],check=True)
            shots=settings['shots']
            if not (type(shots)==int and 0<shots<=1000000):raise ValueError('shots')
            numerical=read(model)['model']
            exchange=api['exchange'](numerical,shots)
            save(root/'measurement.json',exchange)
            if a.ibm_readout:
                subprocess.run([sys.executable,'-I','-B',str(ROOT/'ibm_sqd.py'),str(model),str(samples),
                                '--backend',a.ibm_readout,'--shots',str(shots)],env={**os.environ,**creds},check=True)
            else:
                save(samples,api['aer'](numerical,shots))
        payload=api['packet'](read(model),read(samples))
        save(packet,payload)
    if a.roquo or a.collect:
        if os.name=='nt':
            paths=[subprocess.check_output(['wsl.exe','--','wslpath','-a',str(x)],text=True,encoding='utf8').strip()
                   for x in (ROOT/'roquo_sqd.py',packet,solution)]
            shell=['wsl.exe','--','python3','-I','-B',*paths]
        else:
            shell=[sys.executable,'-I','-B',str(ROOT/'roquo_sqd.py'),str(packet),str(solution)]
        subprocess.run([*shell,'--collect' if a.collect else '--submit'],check=True)
        location='ROQUO'
    else:
        save(solution,api['solve'](payload))
        location='Local'
    render(read(model),read(samples),read(solution),root,location)


if __name__=='__main__':
    main()
