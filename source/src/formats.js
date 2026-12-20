// Cartesian text interchange. Pure data only: input directives never run.
// Grammar references and limits: docs/formats.md
;(() => {
  'use strict';
  const BOHR = 0.529177210544;
  const ELEMENTS = ' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' ');
  const NUMBER = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[ed][+-]?\d+)?$/i;
  const INTEGER = /^[+-]?\d+$/;
  const stripOrca = line => line.split('#', 1)[0].trim();
  const parts = line => line.trim().split(/[\s,]+/);
  const fail = message => { throw new Error(message); };
  const add = (r, warning) => { if (!r.warnings.includes(warning)) r.warnings.push(warning); };
  const ZMATRIX = 'Z-matrix（内部座標）や変数は未対応です。直交座標 X Y Z で保存してください。';
  const EXTRA = '計算条件や追加指定は自動で引き継ぎません。再計算・書き出しの前に設定を確認してください。';
  function number(s) {
    return NUMBER.test(s) ? Number(s.replace(/[dD]/, 'e')) : NaN;
  }
  function element(s) {
    const symbol = /^\d+$/.test(s) ? ELEMENTS[+s] : s[0]?.toUpperCase() + s.slice(1).toLowerCase();
    if (ELEMENTS.indexOf(symbol) < 1) fail('元素は H〜Rn および Fr〜Lr に対応しています。ダミー原子、ゴースト原子、点電荷、周期セルは未対応です。');
    return symbol;
  }
  function atom(label, values, scale = 1) {
    const el = element(label);
    const [x, y, z] = values.map(v => number(v) * scale);
    if (values.length !== 3 || ![x,y,z].every(Number.isFinite)) fail('X Y Z には有限の数値が必要です。' + ZMATRIX);
    return {el, x, y, z};
  }
  function geometry(atoms) {
    if (!Array.isArray(atoms) || atoms.length < 1 || atoms.length > 4096) fail('1〜4096 原子の構造に対応しています。');
    let total = 0;
    for (const [i, a] of atoms.entries()) {
      const z = ELEMENTS.indexOf(a?.el);
      if (z < 1 || ![a.x, a.y, a.z].every(v => Number.isFinite(v) && Math.abs(v) <= 1e4))
        fail('元素は H〜Rn および Fr〜Lr、座標は ±10,000 Å の範囲の数値で指定してください。');
      for (let j = 0; j < i; j++) {
        const b = atoms[j];
        if (Math.hypot(a.x-b.x, a.y-b.y, a.z-b.z) < 0.1) fail('原子間距離が 0.1 Å 未満です。座標と単位を確認してください。');
      }
      total += z;
    }
    return total;
  }
  function checkState(r, writing) {
    const total = geometry(r.atoms);
    if (r.charge == null) {
      r.charge = 0;
      add(r, '電荷を読めなかったので 0 と仮定しました。');
    }
    const electrons = total - r.charge;
    if (r.multiplicity == null) {
      r.multiplicity = Math.abs(electrons % 2) + 1;
      add(r, 'スピン多重度を読めなかったので ' + r.multiplicity + ' と仮定しました。');
    }
    if (!Number.isSafeInteger(r.charge) || !Number.isSafeInteger(r.multiplicity) || r.multiplicity < 1)
      fail('電荷は整数、多重度は 1 以上の整数で指定してください。');
    if (electrons < 1 || r.multiplicity > electrons + 1 || (electrons + r.multiplicity) % 2 !== 1) {
      const warning = '電子数とスピン多重度が一致しません。電荷と多重度を確認してください。';
      if (writing) fail(warning);
      add(r, warning);
    }
    if (!writing && r.multiplicity !== 1)
      add(r, '多重度が 1 ではありません。閉殻一重項専用の計算には使えません。');
  }

  function keywords(r, route, orca) {
    r.route = route.trim().slice(0, 4096);
    if (orca) {
      const words = route.toUpperCase().split(/\s+/);
      r.method = words.find(s => /^(?:(?:DLPNO-|RI-|RIJK-(?:SCS-)?|SCS-)?(?:MP[234]|CCSD(?:\(T[01]?\))?)|B3LYP(?:\/G)?|PBE0?|BLYP|BP86|B97-3C|R2SCAN-3C|HF-3C|M06-2X|WB97X\S*|CAM-B3LYP|TPSSH?|SURFF)$/.test(s))
        || words.find(s => /^(?:R|U|RO)?HF$/.test(s)) || '';
      r.basis = words.find(s => /^(?:STO-\dG|[346]-\d{2,3}\+{0,2}G\S*|(?:AUG-)?CC-P\S+|(?:MA-)?DEF2-\S+)$/.test(s) && !s.includes('/')) || '';
      const specific=words.filter(w=>/^(?:SMARTSCF(?:\([A-Z-]+\))?|(?:TIGHT|NORMAL)PNO\/2026|RIJK-(?:SCS-)?MP2|COSX26|SURFF)$/.test(w));
      if(specific.length)r.orca7Keywords=specific;
    } else {
      const model = route.toUpperCase().match(/(?:^|\s)([A-Z0-9(),-]+)\s*\/\s*([A-Z0-9+*(),-]+)/);
      r.method = model?.[1] || '';
      r.basis = model?.[2] || '';
    }
    if (r.method === 'PBE1PBE') r.method = 'PBE0';
    if (r.method === 'B3LYP/G') r.method = 'B3LYP';
  }

  function coordinates(lines, scale, r, orca) {
    return lines.map((line,index) => {
      if(orca){
        const map=line.match(/\s+NewGTO\s+"([A-Za-z0-9,()*+.-]{1,64})"\s+end\s*$/i);
        if(map){(r.basisMap??={})[index+1]=map[1].toLowerCase();line=line.slice(0,map.index)}
      }
      const fields = parts(line.replace(/\([^)]*\)/g, label => {
        if (/^DUMMY$/i.test(label.slice(1,-1))) fail('ダミー原子は未対応です。');
        add(r, '同位体・フラグメントなどの原子ラベルの追加情報を省きました。');
        return '';
      }));
      const name = fields.shift().replace(/^([a-z]{1,2})\d+$/i, '$1');
      if (fields.length < 3) fail(ZMATRIX);
      if (!orca && fields.length === 4 && INTEGER.test(fields[0])) {
        if (+fields.shift() !== 0) add(r, '原子の固定条件は保存されません。');
      }
      if (orca && fields.length > 3 && /^M(?:=|$)/i.test(fields[3])) {
        add(r, '同位体の質量指定は保存されません。');
        fields.length = 3;
      }
      if (fields.length !== 3) fail('原子の追加指定や複合形式は未対応です。元素と X Y Z の 4 列に変換してください。');
      return atom(name, fields, scale);
    });
  }

  function orcaInput(lines, r) {
    lines = lines.map(stripOrca).filter(Boolean);
    const split = lines.findIndex(l => /^\$new_job\b/i.test(l));
    if (split >= 0) {
      lines = lines.slice(0, split);
      add(r, '複数ジョブの先頭だけを読み込みました。');
    }
    const route = lines.filter(l => l.startsWith('!')).map(l => l.slice(1)).join(' ');
    keywords(r, route, true);
    if (route || lines.some(l => l.startsWith('%'))) add(r, EXTRA);
    const start = lines.findIndex(l => /^\*\s*(?:xyz(?:file)?|int(?:ernal)?|gzmt)\b/i.test(l));
    const block = lines.findIndex(l => /^%coords\b/i.test(l));
    const units = lines.join(' ').match(/\bunits\s+(angs(?:trom)?|bohrs?)\b/i);
    const scale = /\bbohrs?\b/i.test(units?.[1] || route) ? BOHR : 1;
    let data,notation='xyz';
    if (start >= 0) {
      const header = lines[start];
      if (/^\*\s*xyzfile/i.test(header)) fail('xyzfile の外部参照は読み込めません。参照先の XYZ を直接開き、電荷と多重度を設定してください。');
      const m = header.match(/^\*\s*(?:xyz|int(?:ernal)?|gzmt)\s+([+-]?\d+)\s+(\+?\d+)$/i);
      if (!m) fail('* xyz の後に電荷とスピン多重度が必要です。');
      notation=header.match(/^\*\s*(\w+)/)[1].toLowerCase();
      r.charge = +m[1]; r.multiplicity = +m[2];
      const end = lines.indexOf('*', start + 1);
      if (end < 0) fail('ORCA の座標ブロック末尾に * が必要です。');
      data = lines.slice(start + 1, end);
      if (lines.slice(end + 1).some(l => /^\*\s*xyz/i.test(l))) add(r, '先頭の座標だけを読み込みました。');
    } else if (block >= 0) {
      const first = lines.findIndex((l,i) => i > block && /^coords$/i.test(l));
      const config = lines.slice(block, first).join(' ');
      notation=config.match(/\bctyp(?:e)?\s+(int(?:ernal)?|gzmt)\b/i)?.[1].toLowerCase()||'xyz';
      const end = lines.findIndex((l,i) => i > first && /^end$/i.test(l));
      if (first < 0 || end < 0) fail('%coords ブロックの coords と end を確認してください。');
      const charge = config.match(/\bcharge\s+([+-]?\d+)\b/i);
      const mult = config.match(/\bmult(?:iplicity)?\s+(\+?\d+)\b/i);
      if (charge) r.charge = +charge[1];
      if (mult) r.multiplicity = +mult[1];
      data = lines.slice(first + 1, end);
    } else fail('ORCA の * xyz または %coords ブロックが見つかりません。');
    if(notation==='xyz')r.atoms=coordinates(data,scale,r,true);
    else{
      if(!globalThis.Structures?.orcaCoordinates)fail(ZMATRIX);
      const preview=Structures.orcaCoordinates(data,notation,scale);
      r.atoms=preview.atoms;
      preview.warnings.forEach(w=>add(r,w));
      add(r,'Internal coordinates converted to Cartesian geometry for preview. Retain the original text for editing.');
    }
  }

  function gaussianInput(lines, r) {
    const split = lines.findIndex(l => /^\s*--link1--/i.test(l));
    if (split >= 0) {
      lines = lines.slice(0, split);
      add(r, '複数ジョブの先頭だけを読み込みました。');
    }
    lines = lines.filter(l => !/^\s*!/.test(l)).map(l => l.split('!', 1)[0].trim());
    let i = lines.findIndex(l => l.startsWith('#'));
    if (i < 0) fail('Gaussian の # から始まる計算指定が見つかりません。');
    function section() {
      const start = i;
      while (lines[i]) i++;
      const block = lines.slice(start, i);
      while (i < lines.length && !lines[i]) i++;
      return block;
    }
    const route = section().join(' ').replace(/^#(?:[pnt]\b)?\s*/i, '');
    if (/\bgeom\s*(?:=\s*)?\(?\s*(?:allcheck|check|checkpoint|chk)\b/i.test(route))
      fail('チェックポイント参照では座標が取得できません。直交座標を含む入力または出力ログを開いてください。');
    keywords(r, route, false);
    add(r, EXTRA);
    r.title = section().join(' ').slice(0, 128);
    const [state, ...data] = section();
    const values = parts(state || '');
    if (values.length < 2 || values.length % 2 || !values.every(n => INTEGER.test(n)))
      fail('Gaussian のタイトル、空行、電荷とスピン多重度の行を確認してください。');
    r.charge = +values[0]; r.multiplicity = +values[1];
    if (values.length > 2) add(r, '全体の電荷と多重度を採用しました。各フラグメントの状態は保存されません。');
    if (!data.length || data[0].startsWith('@')) fail('直交座標がありません。外部参照の代わりに XYZ を開いてください。');
    const bohr = /\bunits\s*(?:=\s*)?\(?\s*(?:bohrs?|au|atomic)\b/i.test(route);
    r.atoms = coordinates(data, bohr ? BOHR : 1, r, false);
  }

  const orientation = /^\s*(?:Standard|Input|Z-Matrix)\s+orientation\s*:/i;
  const orcaTable = /^\s*CARTESIAN COORDINATES\s*\((ANGSTROEM|ANGSTROM|ÅNGSTRÖM|A\.?U\.?|BOHRS?)\)/i;
  const dash = /^\s*-{3,}\s*$/;
  function table(lines, start, orca, bohr) {
    let i = start + 1;
    if (orca) {
      if (dash.test(lines[i])) i++;
      if (bohr && /^\s*NO\s+LB/i.test(lines[i])) i++;
    } else {
      let bars = 0;
      for (; i < lines.length && i <= start + 8; i++) {
        if (/coordinates\s*\((?:bohrs?|a\.?u\.?)\)/i.test(lines[i])) bohr = true;
        if (dash.test(lines[i]) && ++bars === 2) { i++; break; }
      }
      if (bars !== 2) return null;
    }
    const atoms = [];
    for (; i < lines.length; i++) {
      const line = lines[i].trim();
      if (!line || dash.test(line)) break;
      if (orca && /^(?:FINAL SINGLE POINT ENERGY|Total Charge|Multiplicity|SCF |CARTESIAN COORDINATES|\*{3})/i.test(line)) break;
      const f = parts(line);
      const label = orca && !bohr ? f[0] : f[1];
      const n = orca ? (bohr ? 8 : 4) : 6;
      if (f.length !== n && !(!orca && f.length === 5)) return null;
      atoms.push(atom(label, f.slice(-3), bohr ? BOHR : 1));
      if (atoms.length > 4096) fail('1〜4096 原子の構造に対応しています。');
    }
    if (!atoms.length || (!orca && !dash.test(lines[i]))) return null;
    return atoms;
  }

  function sameGeometry(a, b) {
    if (a.length !== b.length) return false;
    const distance = (p,q) => Math.hypot(p.x-q.x, p.y-q.y, p.z-q.z);
    return a.every((p,i) => p.el === b[i].el && a.slice(0,i).every((q,j) =>
      Math.abs(distance(p,q) - distance(b[i], b[j])) < 4e-6));
  }

  function appendFrame(r, atoms, rank) {
    const frames = r.trajectory, prev = frames.at(-1);
    if (prev && (prev.atoms.length !== atoms.length || prev.atoms.some((p,i) => p.el !== atoms[i].el))) {
      frames.length = 0;
      add(r, '元素の並びや原子数が変わったため、末尾の構造系列だけを取り込みました。');
    }
    if (frames.length && sameGeometry(prev.atoms, atoms)) {
      // Gaussian often prints both Input and Standard for the same point,
      // then repeats the final structure after convergence. Prefer Standard.
      if (rank >= prev.rank) { prev.atoms = atoms; prev.rank = rank; }
      return prev;
    }
    const frame = {atoms, energy: null, rank, method: ''};
    if (frames.length === 250) {
      frames.shift();
      add(r, '構造履歴は末尾の 250 件を読み込みました。');
    }
    frames.push(frame);
    return frame;
  }

  // Remove only explicit leading zero modes in a full 3N spectrum. Retain
  // near-zero physical vibrations and imaginary (negative) wavenumbers.
  function vibrationalPart(atoms, values) {
    if (values.length !== 3 * atoms.length) return values;
    const [a,b] = atoms;
    const linear = atoms.slice(2).every(c => {
      const ux=b.x-a.x, uy=b.y-a.y, uz=b.z-a.z, vx=c.x-a.x, vy=c.y-a.y, vz=c.z-a.z;
      return Math.hypot(uy*vz-uz*vy, uz*vx-ux*vz, ux*vy-uy*vx) <= 1e-5*Math.hypot(ux,uy,uz);
    });
    const offset = atoms.length === 1 ? 3 : linear ? 5 : 6;
    return values.slice(0,offset).every(v => v === 0) ? values.slice(offset) : values;
  }

  function energyMatches(requested, reported) {
    if (/MP[34]|CCSD|QCISD/.test(requested)) return reported === 'CCSD(T)';
    if (/MP2/.test(requested)) return reported === 'MP2';
    return true;
  }

  function readAbsorption(lines,i){
    // ORCA 6+ length-gauge table. Exclude magnetic and velocity-gauge tables.
    const header=lines.slice(i+1,i+5).join(' ');
    if(!/\(eV\)/i.test(header)||!/\(nm\)/i.test(header)||!/fosc\(D2\)/i.test(header))return [];
    const rows=[];
    for(let j=i+1;j<Math.min(i+175,lines.length);j++){
      const row=lines[j].trim().split(/\s+/);
      if(row[1]!=='->'){if(rows.length)break;continue}
      if(row.length!==11||!/^0-/.test(row[0])||rows.length===160)return [];
      const [energyEV,wn,wavelengthNM,oscillatorStrength,d2,...d]=row.slice(3).map(number);
      if(![energyEV,wn,wavelengthNM,oscillatorStrength,d2,...d].every(Number.isFinite)||
        energyEV<=0||wn<=0||wavelengthNM<=0||oscillatorStrength<0||d2<0||
        Math.abs(wn-8065.544*energyEV)>1||Math.abs(wavelengthNM-1239.841984/energyEV)>Math.max(.2,wavelengthNM*1e-4))return [];
      rows.push({state:rows.length+1,energyEV,wavelengthNM,oscillatorStrength,transitionDipoleAU:d});
    }
    return rows;
  }
  function output(lines, r, orca) {
    // Avoid combining an earlier job's coordinates and a later job's energy.
    const normal = orca ? /ORCA\s+TERMINATED\s+NORMALLY/i : /Normal termination of Gaussian/i;
    const jobStart = orca ? /^\s*(?:\*+\s*O\s+R\s+C\s+A|JOB NUMBER\s+\d+)/i
      : /^\s*(?:Entering Gaussian System|Link1:\s+Proceeding to internal job step number|#\s*[pnt]?\s*\S)/i;
    let begin = 0, lastEnd = -1, previousBegin = 0;
    for (let i = 0; i < lines.length; i++) {
      if (normal.test(lines[i])) lastEnd = i;
      if (lastEnd >= 0 && (jobStart.test(lines[i]) || (orca ? orcaTable : orientation).test(lines[i]))) {
        previousBegin = begin;
        begin = lastEnd + 1;
        lastEnd = -1;
      }
    }
    const previous = begin && !orca ? lines.slice(previousBegin,begin) : null;
    lines = lines.slice(begin);
    const route = [];
    let lastAtoms = null, atEnergy = null, scf = false, failed = false, incomplete = false;
    let current = null, modeTable = false, frequencyFrame = null;
    let optimized = false, optimizing = false, lastMethod = '', nAtoms = 0;
    const hasAng = orca && lines.some(l => orcaTable.test(l) && /ANGST|ÅNGST/i.test(l));
    r.terminated = false;
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      let m;
      if (normal.test(l)) r.terminated = true;
      if (/error termination|terminated abnormally|aborting the run|ORCA finished by error/i.test(l)) {
        r.terminated = false; failed = true;
      }
      if (/convergence failure|SCF (?:NOT CONVERGED|DID NOT CONVERGE|FAILED TO CONVERGE)|wavefunction not fully converged|convergence criterion not met|optimization (?:stopped|did not converge|failed|has not converged)|maximum number of optimization cycles reached|number of steps exceeded/i.test(l))
        failed = true;
      if (/optimization completed|the optimization has converged/i.test(l)) optimized = true;
      if (/geometry optimization (?:cycle|run)|Berny optimization/i.test(l)) optimizing = true;
      if (orca) {
        if((m=l.match(/^\s*Program Version\s+(\d+\.\d+(?:\.\d+)?)\b/i)))r.programVersion=m[1];
        if(/^\s*ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS\s*$/i.test(l)){
          const states=readAbsorption(lines,i);
          if(states.length)r.excitations=states;else delete r.excitations;
        }
        if (/^\s*VIBRATIONAL FREQUENCIES\s*$/i.test(l)) {
          modeTable = true; r.frequencies = []; frequencyFrame = current;
        } else if (modeTable && (m = l.match(/^\s*\d+\s*:\s*(\S+)\s+cm(?:\*\*|\^)?-1\b/i))) {
          const value = number(m[1]);
          if (Number.isFinite(value) && r.frequencies.length < 768)
            r.frequencies.push(/imaginary/i.test(l) ? -Math.abs(value) : value);
        } else if (modeTable && r.frequencies.length) modeTable = false;
        const echoed = l.replace(/^\s*\|\s*\d+>\s?/, '').trim();
        if (echoed.startsWith('!')) route.push(stripOrca(echoed.slice(1)));
        if ((m = echoed.match(/^\*\s*xyz(?:file)?\s+([+-]?\d+)\s+(\d+)/i))) {
          r.charge = +m[1]; r.multiplicity = +m[2];
        }
        if ((m = l.match(/^\s*Total Charge\b(?:\s+Charge\b)?\s*(?:\.+|[:=])?\s*([+-]?\d+)\s*$/i))) r.charge = +m[1];
        if ((m = l.match(/^\s*Multiplicity\b(?:\s+Mult\b)?\s*(?:\.+|[:=])?\s*(\d+)\s*$/i))) r.multiplicity = +m[1];
        if ((m = l.match(/^\s*Number of atoms\s*\.{2,}\s*(\d+)/i))) nAtoms = +m[1];
        if (/SCF CONVERGED AFTER/i.test(l)) scf = true;
      } else {
        if (/^\s*Harmonic frequencies\b/i.test(l)) r.frequencies = [];
        if ((m = l.match(/^\s*Frequencies\s+--+\s+(.+)$/i))) {
          if (frequencyFrame !== current) r.frequencies = [];
          frequencyFrame = current;
          for (const token of parts(m[1])) {
            const value = number(token);
            if (Number.isFinite(value) && r.frequencies.length < 768) r.frequencies.push(value);
          }
        }
        if (/^\s*#/.test(l)) {
          route.push(l.replace(/^\s*#(?:[pnt]\b)?\s*/i, ''));
          for (let j = i + 1; j < lines.length && j < i+20 && !dash.test(lines[j]) && lines[j].trim(); j++)
            route.push(lines[j].trim());
        }
        if ((m = l.match(/^\s*Charge\s*=\s*([+-]?\d+)\s+Multiplicity\s*=\s*(\d+)/i)) && !/\bfragment\b/i.test(l)) {
          r.charge = +m[1]; r.multiplicity = +m[2];
        }
        if ((m = l.match(/^\s*NAtoms=\s*(\d+)/i))) nAtoms = +m[1];
      }
      if ((orca ? orcaTable : orientation).test(l)) {
        if (orca && hasAng && !/ANGST|ÅNGST/i.test(l)) continue;
        const parsed = table(lines, i, orca, orca && !hasAng);
        if (parsed) {
          current = appendFrame(r, parsed, /^\s*Standard/i.test(l) ? 2 : 1);
          lastAtoms = current.atoms;
        }
        incomplete = !parsed;
        continue;
      }
      let value = null, method = '';
      if (orca) {
        if ((m = l.match(/^\s*FINAL SINGLE POINT ENERGY\s+(\S+)/i))) value = number(m[1]);
      } else if ((m = l.match(/^\s*SCF Done:\s*E\(([^)]+)\)\s*=\s*(\S+)/i))) {
        value = number(m[2]); method = m[1].trim().toUpperCase(); scf = true;
      } else if ((m = l.match(/\b(E(?:RO|U|R)?MP2|E\((?:RO|U|R)?MP2\)|CCSD\(T\))\s*=\s*(\S+)/i))) {
        value = number(m[2]); method = /MP2/i.test(m[1]) ? 'MP2' : 'CCSD(T)';
      }
      if (value !== null) {
        r.energy = Number.isFinite(value) ? value : null;
        lastMethod = method;
        atEnergy = lastAtoms;
        if (current && !incomplete) {
          current.energy = r.energy;
          current.method = method;
        }
        if (incomplete || !Number.isFinite(value)) failed = true;
      }
    }
    keywords(r, route.join(' '), orca);
    optimizing ||= /(?:^|\s)(?:tight|loose|verytight|l-)?opt(?:ts|freq)?\b/i.test(r.route);
    if (!lastAtoms) fail('完全な直交座標表が見つかりません。標準出力ログまたは XYZ を指定してください。');
    r.atoms = lastAtoms;
    r.trajectory = r.trajectory.map(frame => ({
      atoms: frame.atoms, energy: orca || energyMatches(r.method,frame.method) ? frame.energy : null
    }));
    if (incomplete || current !== frequencyFrame) r.frequencies = [];
    else if (orca) r.frequencies = vibrationalPart(lastAtoms,r.frequencies);
    if ((nAtoms && nAtoms !== lastAtoms.length) || incomplete) {
      if (nAtoms && nAtoms !== lastAtoms.length) fail('出力の原子数と座標表が一致しません。完全なログを開いてください。');
      add(r, '末尾の座標表が不完全です。直前の完全な構造だけを取り込みました。');
      r.energy = null;
    }
    if (r.energy !== null && (!atEnergy || !sameGeometry(atEnergy, lastAtoms))) {
      add(r, '末尾の構造とエネルギーの対応を確認できません。構造だけを取り込みました。');
      r.energy = null;
    }
    if (!orca && lastMethod) {
      if (!energyMatches(r.method, lastMethod)) {
        add(r, '指定した相関計算の最終エネルギーを確認できません。SCF 値の代用を避けました。');
        r.energy = null;
      } else r.method = lastMethod;
    }
    if (!r.terminated) add(r, '正常終了を確認できません。ログの末尾とエラーを確認してください。');
    if (failed || (optimizing && !optimized)) {
      r.converged = false;
      add(r, '収束を確認できません。表示されたエネルギーは参考値です。');
    } else if (r.energy !== null && r.terminated && (scf || optimized || orca)) r.converged = true;
    r.trajectory.at(-1).energy = failed ? null : r.energy;
    if (begin) {
      // Gaussian may split Opt Freq into two internal jobs. Only retain the
      // earlier optimization if its endpoint matches the frequency structure.
      let linked = false;
      if (previous && r.frequencies.length && r.trajectory.length === 1 &&
          lines.some(l => /^\s*Link1:\s+Proceeding to internal job step number/i.test(l)) &&
          previous.some(l => /Optimization completed/i.test(l))) {
        const prior = {energy:null, atoms:[], trajectory:[], frequencies:[], warnings:[]};
        try {
          output(previous, prior, false);
          if (prior.converged && prior.charge === r.charge && prior.multiplicity === r.multiplicity &&
              prior.method === r.method && prior.basis === r.basis && sameGeometry(prior.atoms, r.atoms)) {
            r.trajectory = prior.trajectory.slice(0,-1).concat(r.trajectory);
            linked = true;
          }
        } catch { /* An unreadable earlier job must not discard the final one. */ }
      }
      add(r, linked ? '最終構造と計算条件が一致した直前の最適化履歴を結合しました。'
        : '複数ジョブの末尾だけを読み込みました。');
    }
    if (r.energy == null) add(r, '対応する最終エネルギーを取得できませんでした。');
  }

  function parse(text, filename = '') {
    if (typeof text !== 'string' || !text.trim() || text.includes('\0'))
      fail('空ファイルまたはバイナリーは開けません。テキストの入力・出力ファイルを選択してください。');
    if(globalThis.QE&&/Program\s+PWSCF|^\s*&CONTROL\b/im.test(text))return QE.parse(text,filename);
    const lines = text.replace(/^\uFEFF/, '').split(/\r\n?|\n/);
    const r = {format: '', atoms: [], charge: null, multiplicity: null, energy: null, method: '',
      basis: '', warnings: [], trajectory: [], frequencies: [], terminated: null, converged: null};
    if (lines.some(l => orcaTable.test(l) || /^\s*FINAL SINGLE POINT ENERGY\s+/i.test(l))) {
      r.format = 'orca-output'; output(lines,r,true);
    } else if (lines.some(l => orientation.test(l) || /^\s*(?:SCF Done:|Entering Gaussian System)/i.test(l))) {
      r.format = 'gaussian-output'; output(lines,r,false);
    } else if (/\.inp$/i.test(filename) || lines.some(l => /^\s*(?:\*\s*(?:xyz(?:file)?|int(?:ernal)?|gzmt)\b|%coords\b)/i.test(l))) {
      r.format = 'orca-input'; orcaInput(lines,r);
    } else if (/\.(?:gjf|com|gau)$/i.test(filename) || lines.some(l => /^\s*#/.test(l))) {
      r.format = 'gaussian-input'; gaussianInput(lines,r);
    } else fail('対応する ORCA または Gaussian の入力・出力形式を確認できません。');
    checkState(r, false);
    return r;
  }

  function write(molecule, options = {}) {
    const {format, method = 'rhf', basis = 'sto-3g', task = 'sp'} = options;
    const state = {atoms: molecule?.atoms, charge: options.charge ?? molecule?.charge ?? 0,
      multiplicity: options.multiplicity ?? molecule?.multiplicity ?? 1};
    checkState(state, true);
    const {atoms, charge, multiplicity} = state;
    const orca = format === 'orca';
    if (!orca && format !== 'gaussian') fail('書き出し形式は orca または gaussian を指定してください。');
    const methods = new Map([
      ['rhf','RHF'], ['uhf','UHF'], ['mp2','MP2'], ['pbe0',orca ? 'PBE0' : 'PBE1PBE'],
      ['b3lyp',orca ? 'B3LYP/G' : 'B3LYP'],
    ]);
    const tasks = new Map([['sp','SP'],['opt','Opt'],['freq','Freq'],['optfreq','Opt Freq']]);
    const bases = new Map([['sto-3g','STO-3G'],['3-21g','3-21G'],['6-31g','6-31G'],['cc-pvdz','cc-pVDZ']]);
    const m = methods.get(method?.toLowerCase?.()), b = bases.get(basis?.toLowerCase?.()), t = tasks.get(task);
    if (!m || !b || !t) fail('未対応の手法・基底関数・計算の種類です。');
    if (multiplicity !== 1 && m === 'RHF') fail('RHF は一重項用です。開殻系には UHF などを選択してください。');
    // Never copy user-supplied route sections, shell directives, paths or titles.
    const rows = atoms.map(a => [a.el, ...[a.x,a.y,a.z].map(v => v.toFixed(12))].join('  '));
    const status = charge + ' ' + multiplicity;
    const input = orca ? ['! ' + [m,b,t].join(' '), '', '* xyz ' + status, ...rows, '*', '']
      : ['#p ' + m + '/' + b + ' ' + t, '', 'Aether', '', status, ...rows, '', ''];
    const raw=input.join('\n');
    if(options.advanced===undefined&&!options.recovered)return raw;
    if(!globalThis.NativeOptions&&typeof require==='function')require('./native-options.js');
    return globalThis.NativeOptions.decorate(raw,{engine:format,method:method.toLowerCase(),task},options.advanced,options.recovered);
  }

  // Stream through native logs without decoding the entire file into one JS
  // string. Keep complete geometry tables and all termination/error records.
  async function extractLog(blob,{signal,progress=()=>{}}={}){
    if(!blob?.size||blob.size>4*1024**3)fail('Choose a nonempty local output file up to 4 GiB.');
    const decoder=new TextDecoder(),out=['[Aether · extracted records only. Retain the original log.]'];
    const relevant=/^\s*(?:\*+\s*O\s+R\s+C\s+A|JOB NUMBER|Entering Gaussian System|Link1:|Total Charge|Multiplicity|Number of atoms|NAtoms=|Charge\s*=|FINAL SINGLE POINT ENERGY|\|\s*\d+>|!|#|SCF Done:|VIBRATIONAL FREQUENCIES|Harmonic frequencies|Frequencies\s+--|\d+\s*:\s*\S+\s+cm(?:\*\*|\^)?-1)|E(?:RO|U|R)?MP2\s*=|E\((?:RO|U|R)?MP2\)\s*=|CCSD\(T\)\s*=|\b(?:SCF|ERROR|CONVERG\w*|FAILED|TERMINAT\w+|ABORT\w*|optimization|steps exceeded)\b/i;
    let pending='',bytes=0,table='',bars=0,n=0,route=0;
    function line(s){
      if(s.length>1048576||s.includes('\0'))fail('Invalid binary or oversized output line.');
      if(orcaTable.test(s)||orientation.test(s)){table=orcaTable.test(s)?'orca':'gaussian';bars=0;n=0}
      if(/^\s*#/.test(s))route=20;
      if(table||route||relevant.test(s)){
        bytes+=s.length+1;
        if(bytes>32*1024**2||out.length>600000)fail('Extracted log records exceed the browser limit. Split the source by job.');
        out.push(s);
      }
      if(route)route=!s.trim()||dash.test(s)?0:route-1;
      if(table){
        if(dash.test(s))bars++;
        if(!s.trim()||table==='gaussian'&&bars>=3||++n>268)table='';
      }
    }
    for(let i=0;i<blob.size;i+=1024*1024){
      if(signal?.aborted)throw new DOMException('Cancelled','AbortError');
      const chunk=await blob.slice(i,i+1024*1024).arrayBuffer();
      const rows=(pending+decoder.decode(chunk,{stream:true})).split('\n');
      pending=rows.pop();
      if(pending.length>1048576)fail('Oversized output line.');
      for(const s of rows)line(s.replace(/\r$/,''));
      progress(i+chunk.byteLength,blob.size);
    }
    line(pending+decoder.decode());
    return out.join('\n');
  }
  globalThis.Formats = Object.freeze({parse, write, extractLog});
})();
