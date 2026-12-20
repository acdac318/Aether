"""Produce a portable study record. Timers measure local calculations, never network or queue time."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, os, hashlib, json, subprocess, sys, statistics as stats
ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/'docs' if (ROOT/'docs/water-replay.json').is_file() else ROOT.parent/'docs'
def read(file):
    return json.loads(file.read_bytes())
def run(dest):
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[key]='1'
    def invoke(*args):
        subprocess.run([sys.executable,'-I','-B','-X','utf8',*args],cwd=ROOT,check=True)
    invoke('tools/validation-gallery.py',dest/'study')
    invoke('tools/rotation_study.py','--output',dest/'rotation')
    invoke(dest/'rotation/reproduce.py')
    invoke('tools/isotope_benchmark.py','--output',dest/'study/isotopes.json')
    invoke('tools/feature-photo.py',dest/'study/photo.json')

def published_electronic_reference():
    """Build the full 4-qubit electronic Hamiltonian independently of Aether."""
    import time
    import numpy as np
    from pyscf import gto, scf, ao2mo
    # Occupation-number basis. Jordan-Wigner signs count occupied lower bits.
    def reference():
        start=time.perf_counter()
        mol=gto.M(atom='H 0 0 0; H 0 0 .735',basis='sto-3g',spin=0,charge=0,verbose=0)
        hf=scf.RHF(mol)
        hf.chkfile=None
        hf.kernel()
        if not hf.converged:raise RuntimeError('Reference RHF failed')
        c=hf.mo_coeff
        h=c.T @ hf.get_hcore() @ c
        eri=ao2mo.kernel(mol,c,compact=False).reshape(2,2,2,2)
        a=np.zeros((4,16,16))
        for i in range(4):
            bit=1<<i
            for n in range(16):
                if n&bit:a[i,n^bit,n]=(-1)**(n&(bit-1)).bit_count()
        matrix=np.zeros((16,16))
        for i,j in np.ndindex(4,4):
            if i//2!=j//2:continue
            matrix+=h[i%2,j%2]*(a[i].T@a[j])
            for k,l in np.ndindex(4,4):
                if k//2==l//2:
                    matrix+=.5*eri[i%2,j%2,k%2,l%2]*(a[i].T@a[k].T@a[l]@a[j])
        if not np.allclose(matrix,matrix.T,atol=1e-13,rtol=0):raise RuntimeError('Hermiticity')
        before_diag=time.perf_counter()
        values,vectors=np.linalg.eigh(matrix)
        end=time.perf_counter()
        if sum(abs(v)**2 for n,v in enumerate(vectors[:,0]) if n.bit_count()!=2)>1e-12:
            raise RuntimeError('Incorrect charge sector')
        return float(values[0]),matrix,end-start,end-before_diag
    energy,matrix,*_=reference()
    times=[reference() for _ in range(15)]
    if max(abs(row[0]-energy) for row in times)>1e-12:raise RuntimeError('Spectrum drift')
    return dict(electronicHa=energy,matrixHa=matrix.tolist(),order='alpha g, alpha u, beta g, beta u (least significant first)',
                fromGeometrySeconds=[row[2] for row in times],diagonalizationSeconds=[row[3] for row in times])

def assemble(dest):
    source=['tools/validation-study.py','tools/validation-gallery.py','tools/rotation_study.py',
        'tools/water_surface.py','tools/water_variational.py','tools/water_neo_compare.py',
        'tools/lih_reference.py','tools/feature-photo.py','tools/isotope_benchmark.py',
        'bridge/periodic_neo.py','bridge/theory.py','bridge/instanton.py','bridge/nonadiabatic.py',
        'bridge/isotope_pcet.py','bridge/observation_open.py','bridge/hubbard_ring.py','bridge/radial_levels.py',
        'src/quantum.js','src/chem.js','src/excited.js','examples/periodic-neo.json',
        'examples/rotation-study.json','examples/rotation-curve.csv','examples/rotation-reference.csv']
    def sha(file):
        return hashlib.sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    records={key:read(dest/f'study/{key}.json') for key in
             ['molecular','solid','vibrations','li','hubbard','instanton','pcet','decay','crossing','isotopes','photo']}
    records['rotation']={key:read(dest/f'rotation/{key}.json') for key in ['comparison','prediction','provenance','plan']}
    # A second protocol with different qubit reduction and optimizer than the cited preprint.
    code="""require('./src/quantum.js');
    const solve=()=>Quantum.run(Number(process.argv[1]));
    const result=solve(), times=Array.from({length:15},()=>{
      const start=performance.now(), trial=solve();
      if(Math.abs(trial.energy-result.energy)>1e-12)throw Error('VQE drift');
      return (performance.now()-start)/1000;
    });
    console.log(JSON.stringify({result,times,node:process.version,arch:process.arch}));"""
    def vqe(distance):
        return json.loads(subprocess.check_output(['node','-e',code,str(distance)],cwd=ROOT))
    q=records['vqe']=vqe(.741)
    from pyscf import gto, scf, fci,lib
    lib.num_threads(1)
    mf=scf.RHF(gto.M(atom='H 0 0 0; H 0 0 .741',basis='sto-3g',verbose=0))
    mf.chkfile=None
    mf.kernel()
    ci=fci.FCI(mf)
    q['referenceHa']=ci.kernel()[0]
    if not (mf.converged and ci.converged):raise RuntimeError('FCI reference')
    q['paper']=dict(doi='10.26434/chemrxiv-2025-bnp0l',locator='Sections 5.3.1 and 6.1.1',
        status='preprint',reportedEnergyHa=-1.137,approximateSeconds=6,
        protocol='UCCSD, Jordan–Wigner, four qubits, SLSQP, Aer statevector, Ryzen 9 9950X / 64 GB',
        timingComparable=False)
    published=records['electronic']=vqe(.735)
    published['direct']=published_electronic_reference()
    published['nuclearRepulsionHa']=.529177210544/published['result']['distance']
    electronic=published['electronicHa']=published['result']['energy']-published['nuclearRepulsionHa']
    published['paper']=dict(doi='10.1088/2058-9565/aeb4e8',referenceElectronicHa=-1.85727503,
        locator='Benchmark system and problem definition, and discussion of Figure 11',
        protocol='IBM hardware, parity with tapering, 1024 nominal shots, no mitigation',
        approximateMeanWallMinutes=dict(session=32,singleJob=44),timingComparable=False)
    if abs(electronic-published['direct']['electronicHa'])>1e-9 or abs(electronic-published['paper']['referenceElectronicHa'])>5e-9:
        raise RuntimeError('Check the 0.735 angstrom electronic energy and nuclear term')
    sources={
      'electronic':'https://doi.org/'+published['paper']['doi'],
      'rotation':'https://doi.org/10.1016/j.jms.2014.03.011',
      'curve':'https://doi.org/10.1063/1.2173250',
      'isotopes':'https://doi.org/10.1103/PhysRevLett.110.193601',
      'water':'https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=800',
      'heavy':'https://webbook.nist.gov/cgi/cbook.cgi?ID=C7789200&Mask=800',
      'li':'https://webbook.nist.gov/cgi/cbook.cgi?ID=C7580678&Mask=1000',
      'neo':'https://github.com/theorychemyang/pyscf/tree/9e656a3125c9d3e2f6d887189a13cab092c31612',
      'vqe':'https://doi.org/'+q['paper']['doi']}
    records['waterMeasurements']={'H':[1594.59,3656.65,3755.79],'D':[1178.33,2671.46,2788.05],
        'unit':'cm⁻¹','order':['bend','symmetric stretch','asymmetric stretch'],'phase':'gas'}
    def task(k):return records[k]['result']
    entries=[]
    def entry(key,title,kind,quantity,value,ref,unit,seconds,note,*links):
        entries.append(dict(id=key,title=title,comparison=kind,quantity=quantity,calculated=value,
             reference=ref,unit=unit,difference=value-ref if ref is not None else None,seconds=seconds,
             scope=note,sources=[sources[k] for k in links]))
    a=task('molecular')
    m=max(a,key=lambda t:t['absErrorHa'])
    entry('molecular','Water · H/D','External NEO-HF','Largest |ΔE|',m['absErrorHa'],0,'Ha',sum(v['elapsed'] for v in a),
        'Eight energies, two quantum nuclei, four electronic bases. External PySCF-NEO values are archived. The local calculation shares underlying PySCF integrals. Nuclear offsets and covariances are included.','neo')
    a=task('vibrations')
    for iso,name in [('H','H₂O'),('D','D₂O')]:
        spec=a[-1][iso]
        reference=records['waterMeasurements'][iso]
        errs=[v-x for v,x in zip(spec['fundamentalsCm'],reference)]
        entry('vibrations',name+' · 3D anharmonic','Gas experiment','Bend',spec['fundamentalsCm'][0],reference[0],'cm⁻¹',spec['elapsed'],
          'Nuclear solution only. Refit 184 saved electronic points with an eighth-order expansion. 25 × 25 × 32 grid. All three signed residuals (cm⁻¹) '+', '.join(f'{d:+.4f}' for d in errs)+'. This BO surface is separate from the NEO-HF test.', 'water' if iso=='H' else 'heavy')
    ro=records['rotation']
    r=ro['comparison']
    entry('rotation','H₂ · HD · D₂','Published theory','Max |Δν| over 7 lines',r['maxPublishedBODifference'],0,'cm⁻¹',ro['provenance']['solverSeconds'],
      '37 published potential values, J = 0–2. Compare the BO intervals to Niu et al., Tables 3–4. Blank cells have no published comparator. Time excludes electronic structure.','curve','rotation')
    s=r['isotope']['softening']
    entry('rotation','H₂ vs D₂ · rotation','Gas experiment','Difference in softening',s['value'],s['referenceContributions']['measured'],'cm⁻¹',None,
          'J = 0 to 1. Same calculation as above. The 0.01 cm⁻¹ target applies to this difference. Absolute line positions still have larger physical errors.','rotation')
    a=task('solid')
    entry('solid','LiH → LiD · periodic NEO','Mesh sensitivity','Δgap, 4³',a[-1]['shiftMeV'],None,'meV',sum(x['elapsed'] for x in a),
      'Γ through 4³, same 4.08 Å cell and GTH-SZV basis. Shifts (meV) '+', '.join(f"{x['shiftMeV']:+.3f}" for x in a)+'. The physical limit is unresolved.')
    a=task('li')['results']
    entry('li','⁷LiH · isolated molecule','Gas experiment','Harmonic constant',a[-1]['harmonicCm1'],1405.65,'cm⁻¹',a[-1]['seconds'],
      'PySCF, frozen Li core and valence FCI / cc-pVDZ. The four calculations expose active-space and basis sensitivity. The time shown is for the last model.','li')
    iso=records['isotopes']['runs'][-1]
    for key in ['H2','D2']:
        x=iso['isotopes'][key]
        entry('isotopes',key.replace('2','₂')+' · ab initio','Gas experiment','J = 0 fundamental',x['intervalCm1'],x['experimentalCm1'],'cm⁻¹',iso['seconds'] if key=='H2' else None,
            'Shared BO curve, full CI / cc-pVTZ. Includes the electronic scan and both radial solves. Compare with the independent cc-pVDZ run in the record.','isotopes')
    a=records['photo']
    entry('photo','Formaldehyde · UV','Independent TDA','First singlet',a['cis'][0][0],a['tda'][0][0],'eV',stats.median(a['warmMS'][0])/1000,
      'Five CIS excitations and length-gauge oscillator strengths against dense and iterative PySCF TDA. Seven warm runs. Maximum excitation error %.3g eV.'%a['maxDifference'][0])
    a=task('hubbard')
    entry('hubbard','Six-site Hubbard ring','PySCF FCI','Maximum |ΔE/t|',max(abs(x['values']['energyOverT']-x['reference']['energyOverT']) for x in a),0,'t',sum(x['elapsed'] for x in a),
      'Half filling. Bethe equations versus FCI at U/t = 2, 4, 8 and 24. Includes double occupancies. Local time for four Bethe solutions.')
    a=task('instanton')
    entry('instanton','Quartic proton transfer','Analytic limit','H action',a['H']['action'],a['H']['analytic'],'S/ℏ',a['elapsed'],
      'Two coordinates, H/D and 129, 257, 513 beads. Fixed endpoints, 120 fs of imaginary time. This checks the action only.')
    a=task('pcet')
    entry('pcet','PCET · H/D','Detailed balance','H forward / reverse',a['H']['k']/a['H']['reverse'],a['H']['detailedBalance'],'ratio',a['elapsed'],
      'Two displaced harmonic potentials. Internal model test at 298.15 K. The predicted isotope ratio %.4f has no experimental comparator here.'%a['kie'])
    a=task('decay')['trace'][-1]
    entry('decay','Open system · quenching','Analytic decay','Population at 10 fs',a['value'],a['analytic'],'fraction',records['decay']['elapsed'],
       'Two Lindblad channels with combined rate 0.065 fs⁻¹. Compare the complete trace to exponential relaxation.')
    a=task('crossing')
    entry('crossing','Avoided crossing','Time-step sensitivity','Max |ΔP₂|',a['refinement']['max_abs_p2_change'],None,'fraction',records['crossing']['elapsed'],
       'Synthetic two-state wavepacket. Compare 0.02 and 0.01 fs on 1024 points. No experimental branching ratio is inferred.')
    entry('vqe','H₂ · ideal VQE','PySCF FCI','Ground-state energy',q['result']['energy'],q['referenceHa'],'Ha',stats.median(q['times']),
       '0.741 Å, STO-3G. Median of 15 warm runs after one warmup. The cited preprint gives −1.137 Ha and about 6 s. Different processor, single logical qubit and optimizer. Timing ratio withheld.','vqe')
    entry('electronic','H₂ · 0.735 Å','Published theory','Electronic energy',electronic,
       published['paper']['referenceElectronicHa'],'Ha',stats.median(published['times']),
       'Neutral singlet, STO-3G. Subtract the nuclear repulsion from the Aether total before comparing to the electronic Hamiltonian. The published reference is an exact classical diagonalization. IBM device runs in Figure 11 measure another workload.','electronic')
    if len(r['lines'])!=9 or len(task('molecular'))!=8 or not all(x['converged'] for x in task('solid')):
        raise ValueError('Missing protocol measurements')
    files={k:sha(ROOT/k) for k in source}
    return dict(schema='aether.reproductions.v1',version=(ROOT/'bridge/VERSION').read_text().strip(),
        generatedUTC=datetime.now(timezone.utc).isoformat(),sourceSHA256=files,waterSHA256=sha(DOCS/'water-replay.json'),
        scope='Local wall clock samples. No cross-machine speed ratios. Exposure to background load. Full electronic surface construction excluded for water vibrations and rotation.',
        entries=entries,records=records)
if __name__=='__main__':
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('destination',type=Path)
    opt.add_argument('--assemble-existing',action='store_true',help='Use existing local runs in destination, rerun VQE and FCI. Only for packaging.')
    args=opt.parse_args()
    dest=args.destination.resolve()
    if not args.assemble_existing:run(dest)
    record=assemble(dest)
    with (dest/'REPRODUCTIONS.json').open('x',encoding='utf8',newline='\n') as f:
        json.dump(record,f,separators=(',',':'),ensure_ascii=False,allow_nan=False)
        f.write('\n')
    print(len(record['entries']),'comparisons and sensitivity checks')
