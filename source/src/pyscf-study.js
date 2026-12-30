'use strict';
;(()=>{
  if(!globalThis.AetherCitation&&typeof require==='function')require('./aether-citation.js');
  async function files(result,csv){
    const r=External.readResult(result),s=r.calculation;
    if(!s)throw Error('Missing input record.');
    const input=JSON.stringify(s,null,2),o=s.pyscf;
    const task={sp:'single-point energy',freq:'harmonic frequency',opt:'geometry optimization',optfreq:'geometry optimization and harmonic frequency',tda:'TDA',tddft:s.method==='rhf'?'TDHF':'TDDFT'}[s.task];
    const methods=[
      'Aether '+globalThis.AetherCitation.version+' ran a local '+task+' calculation with '+PySCFOptions.methods[s.method]+' and the '+PySCFOptions.bases[s.basis]+' basis in PySCF.',
      'The input comprised '+s.atoms.length+' atoms, with total charge '+s.charge+' and spin multiplicity '+s.multiplicity+'.',
      'The SCF energy threshold was '+(r.execution?.aether?.energyToleranceHa??o.convTol)+' Ha, with a limit of '+o.maxCycle+(o.adaptiveSCF?' cycles per adaptive stage.':' cycles.')+' Density fitting was '+(o.sgx?'used for J with semi-numerical SGX exchange.':o.ri||r.electronicSettings?.integrals==='DF'?'enabled.':r.electronicSettings?.integrals==='fitted'?'used during the iterations. A large fitting set corrected the converged solution.':'disabled.'),
      'The job requested '+s.cores+(s.cores===1?' CPU thread and ':' CPU threads and ')+s.memoryMB+' MB of memory.'
    ];
    if(r.execution?.aether){
      const a=r.execution.aether;
      methods.push('Aether SCF ('+a.mode+') used a residual threshold of '+a.gradientTolerance+' and checked the unshifted final orbitals. The final density started from '+a.seed+'.');
      methods.push('State check '+a.state+'. Internal stability '+(a.internalStable??'untested')+'. External stability '+(a.externalStable??'untested')+'.');
      if(a.warnings.length)methods.push('Check the electronic state before interpreting the result. '+a.warnings.join(', ')+'.');
    }
    if(Object.keys(o.basisMap).length)methods.push('The following basis overrides apply by element or 1-based atom number '+JSON.stringify(o.basisMap)+'.');
    if(o.ecp!=='none')methods.push('The '+o.ecp+' ECP setup replaced '+r.ecpElectrons+' electrons. The job input records the per-atom settings.');
    if(o.soc)methods.push('The generalized Hartree–Fock Hamiltonian included CRENBL spin–orbit terms. Spin multiplicity was not constrained.');
    if(o.spinSeed.length)methods.push('Unrestricted SCF used an atom-dependent initial spin bias '+JSON.stringify(o.spinSeed)+'.');
    if(o.swapAlpha.length||o.swapBeta.length)methods.push('Initial maximum overlap used alpha and beta promotions '+JSON.stringify([o.swapAlpha,o.swapBeta])+'.');
    if(r.newtonFallback)methods.push('After reaching the SCF cycle limit, a Newton solve used the final density as its initial guess.');
    if(r.activeSpace)methods.push('The active space had '+r.activeSpace.electrons+' electrons in '+r.activeSpace.orbitals+' orbitals with initial 1-based indices '+r.activeSpace.indices.join(', ')+'.');
    if(r.eom?.reference==='UCCSD')methods.push('Spin-conserving EOM-EE-UCCSD used a UHF determinant and the ΔMs = 0 excitation sector. These roots have no assigned total spin or oscillator strength.');
    if(r.eom)methods.push('The calculation returned '+r.eom.deltaEV.length+' signed energy differences relative to the '+(r.eom.reference||'CCSD')+' reference in eV '+r.eom.deltaEV.join(', ')+'.');
    if(r.stability)methods.push('Orbital stability status '+JSON.stringify(r.stability)+'. A null value marks an untested channel.');
    if(o.x2c)methods.push('The spin-free one-electron X2C Hamiltonian was used.');
    if(r.electronicSettings)methods.push('PySCF '+r.electronicSettings.pyscfVersion+' used a '+r.electronicSettings.reference+' reference.');
    if(r.reuse?.hit)methods.push('This result was reused from a '+r.reuse.source+' record ('+r.reuse.digest+'). Verify and cite the original source.');
    if(r.electronicSettings?.xc||['pbe0','pbe','b3lyp','wb97x','cam-b3lyp'].includes(s.method))
      methods.push('The PySCF integration grid level was '+o.grid+'.');
    if(PySCFOptions.freezable.includes(s.method))
      methods.push(o.frozen===1?'The lowest occupied spatial orbital was frozen in the correlation step.':o.frozen?'The lowest '+o.frozen+' occupied spatial orbitals were frozen in the correlation step.':'All occupied orbitals were included in the correlation step.');
    if(o.solvent==='ddcosmo')methods.push('The ddCOSMO relative permittivity was '+o.epsilon+'.');
    if(s.task.startsWith('opt'))methods.push('Geometry optimization used BFGS with analytic gradients.');
    if(r.modes)methods.push('Harmonic frequencies used '+(r.numericalHessian?'central differences of analytical gradients at ±0.001 bohr':'an analytical Hessian')+
      (r.masses?' and the following masses in u '+r.masses.join(', '):'')+'.');
    if(r.excitations)methods.push('The calculation requested '+o.roots+' vertical singlet roots.');
    const summary=[
      'The final total energy was '+r.energy.toFixed(12)+' Ha.',
      ...(r.correlationEnergy?['The correlation contribution was '+r.correlationEnergy.toFixed(12)+' Ha.']:[]),
      ...(r.dipoleDebye!=null?['The SCF dipole magnitude was '+r.dipoleDebye.toFixed(6)+' D.']:[]),
      ...(r.modes?.length?['Of '+r.modes.length+' modes, '+r.modes.filter(m=>m.frequency<0).length+' had imaginary frequencies.']:[]),
      ...(r.excitations?.length?['The first reported vertical excitation energy was '+r.excitations[0].energyEV.toFixed(6)+' eV.']:[])
    ];
    const md=['# Local electronic structure calculation','DRAFT FOR REVIEW','## Methods',methods.join(' '),
      '## Results',summary.join(' '),'## Checks before publication',
      'Verify the geometry, spin, basis and numerical convergence. Review the original log and any restart. Orbital energies, dipoles and populations describe the SCF reference. Cite PySCF, the methods, basis sets and any other software or data used.',
      '## Reproduction','Open input.json in Aether Research to review the setup. Confirm local resources before adding it to the queue. Open result.json separately to view the recorded calculation. The XYZ files are for visualization. Full precision coordinates are in the JSON records.',
      'Aether '+globalThis.AetherCitation.version+' · '+r.method.replace(/[^\p{L}\d +().△·/=-]/gu,' ')];
    if(globalThis.crypto?.subtle){
      const bytes=await crypto.subtle.digest('SHA-256',new TextEncoder().encode(input));
      md.push('input.json SHA-256 · '+Array.from(new Uint8Array(bytes),n=>n.toString(16).padStart(2,'0')).join(''));
    }
    md.push('## Aether',Manuscript.citation,'## PySCF references','Check the [PySCF citation guide](https://pyscf.org/about.html) for the applicable software and extension references.',
      'Q. Sun et al., J. Chem. Phys. 165, 102502 (2026). [DOI](https://doi.org/10.1063/5.0337441)',
      'Q. Sun et al., J. Chem. Phys. 153, 024109 (2020). [DOI](https://doi.org/10.1063/5.0006074)',
      'Q. Sun et al., WIREs Comput. Mol. Sci. 8, e1340 (2018). [DOI](https://doi.org/10.1002/wcms.1340)');
    return {'input.json':input,'result.json':JSON.stringify(r,null,2),'results.csv':csv,
      'methods.md':md.join('\n\n')+'\n','initial.xyz':Molecule.toXYZ(s),'final.xyz':Molecule.toXYZ(r),'Aether.bib':Manuscript.bib,'Aether.ris':Manuscript.ris,'CITATION.cff':Manuscript.cff};
  }
  globalThis.PySCFStudy=Object.freeze({files});
})();
