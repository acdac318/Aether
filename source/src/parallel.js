// Export-only Slurm recipes. MPI distributes independent geometries and basis
// choices, never the integrals or density matrix of one SCF calculation.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const choices=Object.freeze(['sto-3g','6-31g','cc-pvdz','def2-svp','def2-tzvp']);
  const methods=Object.freeze(['RHF','PBE0','B3LYP','PBE']);
  const modes=['array','mpi','hybrid'];
  const plugins=['pmix','pmix_v3','pmix_v4','pmi2'];
  const format='aether.parallel.v1';
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  function integer(n,min,max,label){
    check(Number.isSafeInteger(n)&&n>=min&&n<=max,label+' · '+min+'–'+max);
    return n;
  }
  function keys(x,allowed){
    check(x!==null&&typeof x==='object'&&!Array.isArray(x)&&Object.getPrototypeOf(x)===Object.prototype&&
      Object.keys(x).every(k=>allowed.includes(k)),'Unexpected data or field.');
  }
  const distance=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
  function validateCoordinates(atoms){
    for(let i=0;i<atoms.length;i++){
      const a=atoms[i];
      check(elements.indexOf(a.el)>0&&[a.x,a.y,a.z].every(v=>Number.isFinite(v)&&Math.abs(v)<=10000),
        t('Use H–Ar and finite coordinates within ±10,000 Å.','H〜Ar、±10,000 Å 以内の有限な座標を指定してください。'));
      for(let j=0;j<i;j++)check(distance(a,atoms[j])>=.1,t('Atoms collide during this scan.','スキャン中に原子が近づきすぎます。'));
    }
  }
  function capacity(el,basis){
    const z=elements.indexOf(el);
    if(basis==='def2-svp'&&(z===3||z===4||z===11))return z===11?15:9;
    if(basis==='def2-tzvp'&&[3,4,11,12].includes(z))return z===3?14:z===4?19:32;
    const dims={'sto-3g':[1,5,9],'6-31g':[2,9,13],'cc-pvdz':[5,14,18],
      'def2-svp':[5,14,18],'def2-tzvp':[6,31,37]};
    return dims[basis][z<=2?0:z<=10?1:2];
  }
  function plan(m,options={}){
    keys(options,['sweep','pair','start','end','points','bases','method','mode','nodes','ranksPerNode','arrays','concurrent','threads','memoryGB','minutes','gpu','mpi','partition']);
    const {sweep='distance',pair=[0,1],points=9,bases=['sto-3g','6-31g'],method='RHF',
      mode='mpi',nodes=mode==='array'?1:2,ranksPerNode=1,threads=2,memoryGB=4,minutes=30,
      gpu=false,mpi='pmix',partition=''}=options;
    check(m&&Array.isArray(m.atoms)&&m.atoms.length&&m.atoms.length<=64,t('Choose 1–64 atoms.','原子数は 1〜64 です。'));
    const atoms=m.atoms.map(a=>({el:a?.el,x:a?.x,y:a?.y,z:a?.z}));
    validateCoordinates(atoms);
    const charge=integer(m.charge===undefined?0:m.charge,-512,512,'Charge');
    const electrons=atoms.reduce((s,a)=>s+elements.indexOf(a.el),-charge);
    check((m.multiplicity===undefined||m.multiplicity===1)&&electrons>0&&electrons%2===0,
      t('Use a closed-shell singlet with an even electron count.','正の偶数電子をもつ閉殻一重項に対応します。'));
    check(Array.isArray(bases)&&bases.length>=1&&bases.length<=choices.length&&new Set(bases).size===bases.length&&
      bases.every(b=>choices.includes(b)),t('Choose one or more distinct basis sets.','異なる基底関数を一つ以上選んでください。'));
    for(const b of bases){
      const count=atoms.reduce((s,a)=>s+capacity(a.el,b),0);
      check(2*count>=electrons&&count<=2048,'Check electron count or the 2,048 AO limit for '+b);
    }
    check(methods.includes(method)&&modes.includes(mode)&&plugins.includes(mpi)&&['distance','basis'].includes(sweep)&&typeof gpu==='boolean',
      'Unsupported method, scheduler or accelerator.');
    check(typeof partition==='string'&&(!partition||/^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,47}$/.test(partition)),'Invalid Slurm partition name.');
    const n=sweep==='distance'?integer(points,2,81,'Scan points'):1;
    const tasks=n*bases.length;
    check(tasks>=2&&tasks<=256,t('Choose 2–256 independent calculations.','独立した計算点を 2〜256 個指定してください。'));
    let scan=null;
    if(sweep==='distance'){
      check(Array.isArray(pair)&&pair.length===2&&pair.every(i=>Number.isInteger(i)&&i>=0&&i<atoms.length)&&pair[0]!==pair[1],
        t('Choose two different atoms.','異なる 2 原子を指定してください。'));
      const original=distance(atoms[pair[0]],atoms[pair[1]]);
      const start=options.start===undefined ? .9*original : options.start;
      const end=options.end===undefined ? 1.3*original : options.end;
      check([start,end].every(v=>Number.isFinite(v)&&v>=.15&&v<=30)&&Math.abs(start-end)>=1e-6,
        t('Choose distinct endpoints from 0.15 to 30 Å.','0.15〜30 Å の異なる始点と終点を指定してください。'));
      scan={pair:[...pair],start,end,points:n};
    }
    integer(nodes,1,32,'Nodes');integer(ranksPerNode,1,gpu?8:32,'Ranks per node');
    integer(threads,1,64,'Threads per rank');integer(memoryGB,1,128,'GiB per rank');integer(minutes,1,1440,'Minutes');
    check(threads*ranksPerNode<=256&&memoryGB*ranksPerNode<=1024,'Request exceeds 256 CPUs or 1,024 GiB per node.');
    const ranks=nodes*ranksPerNode;
    check(mode!=='array'||ranks===1,'Array-only mode uses one node and rank per task.');
    const arrays=options.arrays===undefined?(mode==='array'?tasks:mode==='hybrid'?Math.min(4,Math.floor(tasks/ranks)):1):options.arrays;
    integer(arrays,mode==='mpi'?1:2,mode==='mpi'?1:tasks,'Array size');
    check(ranks*arrays<=tasks,t('Reduce ranks or array size so every rank has work.','全ランクに計算を割り当てられるようにランク数または配列数を減らしてください。'));
    const concurrent=integer(options.concurrent===undefined?Math.min(2,arrays):options.concurrent,1,Math.min(arrays,32),'Concurrent jobs');
    const p={atoms,charge,sweep,scan,bases:[...bases],method,mode,nodes,ranksPerNode,threads,memoryGB,minutes,gpu,mpi,partition,
      ranks,arrays,concurrent,tasks};
    for(let i=0;i<n;i++)validateCoordinates(point(p,i*bases.length).atoms);
    return p;
  }
  function point(p,index){
    integer(index,0,p.tasks-1,'index');
    const step=Math.floor(index/p.bases.length),basis=p.bases[index%p.bases.length],atoms=p.atoms.map(a=>({...a}));
    let r=null;
    if(p.scan){
      const {pair:[i,j],start,end,points}=p.scan;
      r=start+(end-start)*step/(points-1);
      const a=atoms[i],b=atoms[j],ratio=r/distance(a,b);
      for(const k of ['x','y','z'])b[k]=a[k]+ratio*(b[k]-a[k]);
    }
    return {index,step,basis,distance:r,atoms};
  }
  function assignment(p,array,rank){
    integer(array,0,p.arrays-1,'Array index');integer(rank,0,p.ranks-1,'MPI rank');
    const indices=[];
    for(let i=array*p.ranks+rank;i<p.tasks;i+=p.arrays*p.ranks)indices.push(i);
    return indices;
  }
  function program(p){
    const payload=JSON.stringify(p);
    check(!/['\\\n\r]/.test(payload)&&payload.length<32768,'Unsafe scheduler payload.');
    return `import gc, json, math, os
from pathlib import Path

P = json.loads(r'${payload}')
AXES = ('x', 'y', 'z')

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def env(name):
    value = os.environ.get(name, '')
    require(value.isascii() and value.isdecimal() and len(value) <= 16, 'Missing or invalid Slurm setting ' + name)
    return int(value)

def indices(array, rank):
    require(0 <= array < P['arrays'] and 0 <= rank < P['ranks'], 'Invalid worker index')
    return range(array * P['ranks'] + rank, P['tasks'], P['arrays'] * P['ranks'])

def geometry(index):
    require(0 <= index < P['tasks'], 'Invalid point')
    step, col = divmod(index, len(P['bases']))
    coords = [[a[k] for k in AXES] for a in P['atoms']]
    scan, distance = P['scan'], None
    if scan:
        i, j = scan['pair']
        distance = scan['start'] + (scan['end']-scan['start']) * step / (scan['points']-1)
        ratio = distance / math.dist(coords[i], coords[j])
        coords[j] = [x + ratio*(y-x) for x, y in zip(coords[i], coords[j])]
    require(all(math.dist(coords[i], coords[j]) >= .1 for i in range(len(coords)) for j in range(i)), 'Atom collision')
    return P['bases'][col], distance, [(a['el'], xyz) for a, xyz in zip(P['atoms'], coords)]

def compute(index):
    from pyscf import gto, scf, dft, lib
    basis, distance, atoms = geometry(index)
    lib.num_threads(P['threads'])
    mol = gto.M(atom=atoms, unit='Angstrom', basis=basis, charge=P['charge'], spin=0,
                max_memory=720*P['memoryGB'], verbose=0)
    require(0 < mol.nelectron <= 2*mol.nao_nr() and mol.nao_nr() <= 2048, 'Unsupported orbital count')
    if P['method'] == 'RHF':
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = P['method']
        mf.grids.level = 3
    mf = mf.density_fit()
    if P['gpu']:
        import cupy
        import gpu4pyscf
        require(cupy.cuda.runtime.getDeviceCount() == 1, 'Expected one visible CUDA device per rank')
        cupy.cuda.Device(0).use()
        mf = mf.to_gpu()
        require(type(mf).__module__.startswith('gpu4pyscf.'), 'GPU conversion did not produce a GPU solver')
    mf.max_cycle = 100
    mf.conv_tol = 1e-9
    mf.chkfile = None
    energy = float(mf.kernel())
    require(mf.converged and math.isfinite(energy), 'SCF convergence failure')
    return dict(index=index, basis=basis, distance=distance, energy=energy, converged=True, nao=int(mol.nao_nr()))

def main():
    job = env('SLURM_JOB_ID')
    require(job > 0 and env('SLURM_JOB_NUM_NODES') == P['nodes'], 'Allocation does not match node count')
    require(env('SLURM_NTASKS') == P['ranks'] and env('SLURM_CPUS_PER_TASK') == P['threads'], 'CPU allocation mismatch')
    if P['arrays'] > 1:
        group, array = env('SLURM_ARRAY_JOB_ID'), env('SLURM_ARRAY_TASK_ID')
        require(group > 0 and env('SLURM_ARRAY_TASK_COUNT') == P['arrays'], 'Array allocation mismatch')
    else:
        require('SLURM_ARRAY_TASK_ID' not in os.environ, 'Unexpected array context')
        group, array = job, 0
    comm, rank = None, env('SLURM_PROCID')
    if P['mode'] != 'array':
        from mpi4py import MPI
        comm = MPI.COMM_WORLD
        require(comm.Get_size() == P['ranks'] and comm.Get_rank() == rank, 'MPI launch mismatch')
    else:
        require(rank == 0, 'Array mode expects one rank')
    target = Path(f'aether-grid-{group}-{array:03d}.json')
    require(not target.exists(), 'Results already exist')
    # Refuse executable PySCF configuration in either search directory.
    for key in ('PYSCF_CONFIG_FILE', 'PYSCF_EXT_PATH', 'PYSCF_TMPDIR'):
        os.environ.pop(key, None)
    for folder in ('.', os.environ.get('HOME', '.')):
        require(not os.path.isfile(os.path.join(folder,'.pyscf_conf.py')), 'Use a clean PySCF environment')
    os.environ['PYSCF_DISABLE_EVAL'] = '1'
    scratch = os.environ.get('SLURM_TMPDIR')
    if scratch:
        require(os.path.isabs(scratch) and os.path.isdir(scratch), 'Invalid local scratch')
        os.environ['PYSCF_TMPDIR'] = scratch
    import pyscf
    version = dict(pyscf=pyscf.__version__)
    if P['gpu']:
        import gpu4pyscf, cupy
        version.update(gpu4pyscf=getattr(gpu4pyscf, '__version__', 'unknown'), cupy=cupy.__version__)
    records = []
    for index in indices(array, rank):
        row = compute(index)
        gc.collect()
        records.append(dict(row, rank=rank))
        print('point', index, row['basis'], row['energy'], 'Ha', flush=True)
    chunk = (version, records)
    parts = comm.gather(chunk, root=0) if comm else [chunk]
    if rank == 0:
        require(all(v == version for v, _ in parts), 'Compute node software versions differ')
        rows = sorted((r for _, group_rows in parts for r in group_rows), key=lambda r:r['index'])
        expected = sorted(i for k in range(P['ranks']) for i in indices(array,k))
        require([r['index'] for r in rows] == expected, 'Missing or duplicate points')
        out = dict(format='aether.parallel.v1', plan=P, group=str(group), array=array, versions=version, records=rows, energyUnit='Ha')
        with target.open('x', encoding='utf-8') as stream:
            json.dump(out, stream, allow_nan=False, separators=(',',':'))
            stream.write('\\n')
        print('Saved', target, flush=True)

if __name__ == '__main__':
    main()`;
  }
  function script(m,options={}){
    const p=plan(m,options),array=p.arrays>1;
    return ['#!/bin/sh','#SBATCH --job-name=aether-grid',
      '#SBATCH --nodes='+p.nodes,'#SBATCH --ntasks='+p.ranks,'#SBATCH --ntasks-per-node='+p.ranksPerNode,
      '#SBATCH --cpus-per-task='+p.threads,'#SBATCH --mem='+(p.memoryGB*p.ranksPerNode)+'G','#SBATCH --time='+p.minutes,
      '#SBATCH --output=aether-grid-'+(array?'%A-%a':'%j')+'.log',
      ...(array?['#SBATCH --array=0-'+(p.arrays-1)+'%'+p.concurrent]:[]),
      ...(p.partition?['#SBATCH --partition='+p.partition]:[]),...(p.gpu?['#SBATCH --gpus-per-task=1']:[]),
      '','set -eu','umask 077','export OMP_NUM_THREADS='+p.threads,'export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
      '# The same fixed program is passed to every rank. No shared stdin dependency.',
      'program=$(cat <<\'AETHER_END_PYTHON\'',program(p),'AETHER_END_PYTHON',')',
      'srun --kill-on-bad-exit=1 --mpi='+(p.mode==='array'?'none':p.mpi)+(p.gpu?' --gpus-per-task=1 --gpu-bind=single:1':'')+
        ' python3 -I -B -c "$program"',''].join('\n');
  }

  function reconstruct(input){
    keys(input,['atoms','charge','sweep','scan','bases','method','mode','nodes','ranksPerNode','threads','memoryGB',
      'minutes','gpu','mpi','partition','ranks','arrays','concurrent','tasks']);
    const {atoms,charge,scan,ranks,tasks,...opts}=input;
    if(scan!==null)keys(scan,['pair','points','start','end']);
    const p=plan({atoms,charge},{...opts,...scan});
    check(p.ranks===ranks&&p.tasks===tasks&&JSON.stringify(input)===JSON.stringify(p),'Inconsistent plan.');
    return p;
  }
  function collect(files){
    check(Array.isArray(files)&&files.length>0&&files.length<=256,t('Select the entire result set.','結果ファイル一式を選択してください。'));
    const all=files.map(x=>typeof x==='string'?JSON.parse(x):x);
    const first=all[0],p=reconstruct(first.plan),signature=JSON.stringify(p);
    check(files.length===p.arrays,t('Missing array outputs. Expected ','配列の結果が不足しています。必要数 ')+p.arrays);
    const rows=Array(p.tasks),seen=new Set(),versions=first.versions;
    const labels=p.gpu?['pyscf','gpu4pyscf','cupy']:['pyscf'];
    keys(versions,labels);
    check(labels.every(k=>typeof versions[k]==='string'&&/^[a-zA-Z0-9_.+-]{1,48}$/.test(versions[k])),'Invalid software versions.');
    for(const item of all){
      keys(item,['format','plan','group','array','versions','records','energyUnit']);
      check(item.format===format&&item.energyUnit==='Ha'&&item.group===first.group&&typeof item.group==='string'&&/^[1-9]\d{0,15}$/.test(item.group)&&
        JSON.stringify(item.plan)===signature&&JSON.stringify(item.versions)===JSON.stringify(versions),'Mixed job IDs, software, plans or units.');
      integer(item.array,0,p.arrays-1,'Array index');
      check(!seen.has(item.array)&&Array.isArray(item.records)&&item.records.length&&item.records.length<=p.tasks,'Invalid or duplicate array result.');
      seen.add(item.array);
      for(const r of item.records){
        keys(r,['index','rank','basis','distance','energy','converged','nao']);
        const {index,step,basis,distance}=point(p,r.index);
        const nao=p.atoms.reduce((s,a)=>s+capacity(a.el,basis),0);
        check(!rows[index]&&assignment(p,item.array,r.rank).includes(index)&&basis===r.basis&&r.nao===nao&&r.converged===true&&
          Number.isFinite(r.energy)&&Math.abs(r.energy)<1e8&&(distance===null?r.distance===null:
            Number.isFinite(r.distance)&&Math.abs(distance-r.distance)<1e-9),'Invalid, duplicated or unconverged calculation.');
        rows[index]={index,step,basis,distance,energy:r.energy,nao,rank:r.rank,array:item.array};
      }
    }
    check(rows.filter(Boolean).length===p.tasks,'Incomplete parallel result set.');
    const minima=p.bases.map(basis=>{
      const profile=rows.filter(r=>r.basis===basis);
      const best=profile.reduce((a,b)=>a.energy<=b.energy?a:b);
      for(const r of profile)r.deltaKJmol=(r.energy-best.energy)*2625.49963948;
      return {...best};
    });
    return {plan:p,group:first.group,versions,minima,rows};
  }
  function csv(result){
    return ['index,step,method,basis,distance_A,energy_Ha,relative_to_basis_min_kJ_mol,nao,array,rank',
      ...result.rows.map(r=>[r.index,r.step,result.plan.method,r.basis,r.distance,r.energy,r.deltaKJmol,r.nao,r.array,r.rank].join(','))].join('\r\n')+'\r\n';
  }
  globalThis.Parallel=Object.freeze({plan,script,collect,point,assignment,csv,choices,methods});
})();
