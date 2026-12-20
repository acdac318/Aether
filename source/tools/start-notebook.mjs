// One source for both the native notebook and the single-paste Colab recipe.
export function startNotebook({name,digest,data}){
  const version=name.match(/^aether_research-([a-z0-9.]+)-py3-none-any\.whl$/i)?.[1];
  if(!version)throw Error('Use an Aether Research wheel for the Colab notebook.');
  const install=[
    'import base64, hashlib, pathlib',
    'wheel = pathlib.Path("'+name+'")',
    'payload = base64.b64decode("""',
    ...data.match(/.{1,120}/g),
    '""")',
    'if hashlib.sha256(payload).hexdigest() != "'+digest+'":',
    '    raise ValueError("Incomplete Aether wheel. Copy the entire example again.")',
    'wheel.write_bytes(payload)',
    '!pip install -q ./'+name,
  ].join('\n');
  const imports='import aether_research as ae\nprint("Aether", ae.__version__)';
  const run=[
    'distance = 0.74  # Angstrom. Change this and run the cell again.',
    'result = ae.compute(name="Hydrogen", atoms=[',
    '    dict(el="H", x=0, y=0, z=z) for z in (0, distance)',
    '])',
    'print("SCF converged:", result["converged"])',
    'if result["converged"]:',
    '    print("RHF/STO-3G energy (Ha):", result["energy"])'
  ].join('\n');
  const cell=(cell_type,id,source)=>({cell_type,id,metadata:{id},source:source.match(/[^\n]*\n|[^\n]+$/g),
    ...(cell_type==='code'?{execution_count:null,outputs:[]}:{})});
  return {nbformat:4,nbformat_minor:5,metadata:{kernelspec:{name:'python3',display_name:'Python 3',language:'python'},colab:{name:'Aether_Start.ipynb'}},cells:[
    cell('markdown','environment','# Environment setup\nUse a CPU runtime. This notebook includes Aether Research '+version+'. The first cell verifies the bundled wheel and installs it with its dependencies.'),
    cell('code','install',install),cell('code','import',imports),
    cell('markdown','calculation','# First calculation\nCalculate the total energy of H₂ with RHF/STO-3G. Check convergence before interpreting the energy.'),
    cell('code','hydrogen',run)
  ]};
}
