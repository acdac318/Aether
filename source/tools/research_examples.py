"""Build examples from input decks only. Recorded output is never a calculation input."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def examples():
    def deck(k):return json.loads((ROOT/'examples'/(k+'.json')).read_bytes())
    h2=[dict(el='H',x=0,y=0,z=z) for z in [0,.74]]
    jobs={m:dict(kind='pyscf',atoms=h2,basis='sto-3g',method=m) for m in ['rhf','mp2','ccsd','ccsd(t)','casci','casscf','b3lyp']}
    for m in ['casci','casscf']:jobs[m]['pyscf']=dict(activeElectrons=2,activeOrbitals=2)
    jobs['uhf']=dict(kind='pyscf',method='uhf',multiplicity=2,atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=.97)],basis='sto-3g')
    for m in ['IR','TDA','NMR']:
        jobs[m.lower()]=dict(kind=m,atoms=h2,method='rhf',basis='sto-3g',optimize=False)
    jobs['tda']['roots']=1
    for m in ['HF','DFT','FCI','MP2','CASCI','CASSCF','TDDFT']:
        q=dict(kind='NEO-'+m,atoms=h2,basis='sto-3g',nuclei=[dict(atom=2,isotope='H')])
        if m in ('CASCI','CASSCF'):q.update(activeElectrons=2,activeOrbitals=2)
        jobs['neo-'+m.lower()]=q
    for k in 'periodic-neo ice-rules phase-diagram instanton instanton-splitting pcet-anharmonic porous mlp-search quantum-observation isotope-sweep transfer-routes tunnel-dynamics dmrg-hubbard diamond-bands optical-bulk wannier-eph solid-defects solid-transport solid-magnetism crystal-symmetry material-response vibronic atom-pimd selected-ci active-space lattice-lih instanton-sampling hubbard-ring nuclear-path'.split():
        jobs[k]=deck(k)
    return jobs
if __name__=='__main__':
    out=ROOT/'bridge'/'research_examples.json'
    out.write_text(json.dumps(examples(),ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
