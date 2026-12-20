// Neutral H2, gerade singlet block. Basis, derivation and reference data: docs/quantum.md.
;(() => {
  "use strict";
  const BOHR = 0.529177210544; // Å
  const { PI, exp, sqrt, sin, cos } = Math;
  const primitives = [
    [3.42525091, 0.15432897],
    [0.62391373, 0.53532814],
    [0.16885540, 0.44463454],
  ].map(([a, d]) => [a, d * (2 * a / PI) ** 0.75]);

  // F0(t) = integral from 0 to 1 of exp(-t u²) du. Use positive terms to
  // avoid cancellation. Beyond t=36 the omitted Gaussian tail is below 4e-18.
  function boys(t) {
    if (t > 36) return 0.5 * sqrt(PI / t);
    let sum = 1, term = 1;
    for (let k = 1; k <= 160; k++) {
      term *= 2 * t / (2 * k + 1);
      sum += term;
      if (term < 1e-16 * sum) break;
    }
    return exp(-t) * sum;
  }

  // Nuclei at 0 and R on the same axis. Each contracted pair produces nine
  // primitive products, reused by all electron repulsion integrals.
  function product(A, B, R) {
    let overlap = 0, core = 0;
    const terms = [];
    for (const [a, ca] of primitives) {
      for (const [b, cb] of primitives) {
        const p = a + b, center = (a * A + b * B) / p;
        const reduced = a * b / p, t = reduced * (A - B) ** 2;
        const weight = ca * cb * exp(-t);
        const s = weight * (PI / p) ** 1.5;
        const kinetic = s * reduced * (3 - 2 * t);
        const attraction = -2 * PI / p * weight *
          (boys(p * center ** 2) + boys(p * (center - R) ** 2));
        overlap += s;
        core += kinetic + attraction;
        terms.push({ p, center, weight });
      }
    }
    return { overlap, core, terms };
  }

  function repulsion(left, right) {
    let sum = 0;
    for (const a of left.terms) {
      for (const b of right.terms) {
        const p = a.p + b.p, q = a.p * b.p;
        sum += a.weight * b.weight * boys(q / p * (a.center - b.center) ** 2) / (q * sqrt(p));
      }
    }
    return 2 * PI ** 2.5 * sum;
  }

  function hamiltonian(R) {
    const aa = product(0, 0, R), ab = product(0, R, R), bb = product(R, R, R);
    const self = repulsion(aa, aa), direct = repulsion(aa, bb);
    const mixed = repulsion(aa, ab), exchange = repulsion(ab, ab);
    const sg = aa.overlap + ab.overlap, su = aa.overlap - ab.overlap;
    // In the determinants |g²>, |u²>, include nuclear repulsion once.
    function diagonal(sign, s) {
      return 1 / R + 2 * (aa.core + sign * ab.core) / s
        + (self + direct + 4 * sign * mixed + 2 * exchange) / (2 * s ** 2);
    }
    const g = diagonal(1, sg), u = diagonal(-1, su);
    return { i: (g + u) / 2, x: (self - direct) / (2 * sg * su), z: (g - u) / 2 };
  }

  // Ideal single-qubit probabilities, ordered by the measured bit (0, 1).
  function simulate(theta) {
    const a = cos(theta / 2), b = sin(theta / 2);
    return { x: [(a + b) ** 2 / 2, (a - b) ** 2 / 2], z: [a * a, b * b] };
  }

  function circuit(distance, theta, axis) {
    return [
      "OPENQASM 2.0;",
      'include "qelib1.inc";',
      `// H2 STO-3G, R = ${distance} angstrom, ${axis} measurement`,
      "qreg q[1];",
      "creg c[1];",
      `ry(${theta.toFixed(16)}) q[0];`,
      ...(axis === "X" ? ["h q[0];"] : []),
      "measure q[0] -> c[0];",
      "",
    ].join("\n");
  }

  function run(distance = 0.74) {
    if (!Number.isFinite(distance) || distance < 0.3 || distance > 5) {
      throw new RangeError("H₂ の核間距離は 0.30〜5.00 Å で指定してください。");
    }
    const h = hamiltonian(distance / BOHR);
    function objective(theta) {
      const p = simulate(theta);
      return h.i + h.x * (p.x[0] - p.x[1]) + h.z * (p.z[0] - p.z[1]);
    }
    // Parameter-shift gradient descent, initialized at the RHF determinant.
    let theta = 0;
    const energies = [objective(theta)];
    const step = 0.75 / (Math.abs(h.x) + Math.abs(h.z));
    for (let k = 0; k < 60; k++) {
      const grad = (objective(theta + PI / 2) - objective(theta - PI / 2)) / 2;
      if (Math.abs(grad) < 1e-10) break;
      theta -= step * grad;
      energies.push(objective(theta));
    }
    return {
      distance, theta, hamiltonian: h, energies, hfEnergy: energies[0],
      energy: energies[energies.length - 1], exactEnergy: h.i - Math.hypot(h.x, h.z),
      probabilities: simulate(theta),
      qasm: { x: circuit(distance, theta, "X"), z: circuit(distance, theta, "Z") },
    };
  }

  function statistics(counts, axis) {
    const error = new TypeError(`${axis} 測定の 0 と 1 の回数を、合計 2 回以上の非負整数で入力してください。`);
    if (!counts || typeof counts !== "object" ||
        Object.keys(counts).some(key => key !== "0" && key !== "1")) throw error;
    const [n0, n1] = ["0", "1"].map(key =>
      Object.prototype.hasOwnProperty.call(counts, key) ? counts[key] : 0);
    const n = n0 + n1;
    if (![n0, n1, n].every(Number.isSafeInteger) || n0 < 0 || n1 < 0 || n < 2) throw error;
    const mean = (n0 - n1) / n;
    return { n, mean, varianceOfMean: (1 - mean ** 2) / (n - 1) };
  }

  function fromCounts(result, counts) {
    const h = result?.hamiltonian;
    if (!h || ![h.i, h.x, h.z].every(Number.isFinite)) {
      throw new TypeError("測定した回路に対応する H₂ の計算結果を指定してください。");
    }
    const x = statistics(counts?.x, "X"), z = statistics(counts?.z, "Z");
    return {
      energy: h.i + h.x * x.mean + h.z * z.mean,
      standardError: sqrt(h.x ** 2 * x.varianceOfMean + h.z ** 2 * z.varianceOfMean),
      shots: { x: x.n, z: z.n },
    };
  }

  // Measurement bundles are data only. Rebuild circuits locally before
  // decoding the external counts. No externally supplied energies are used.
  const bundleFormat='aether.measurements.v1';
  function job(method,shots,system){
    return {format:bundleFormat,method,shots,system,circuits:[]};
  }
  function addCircuit(job,id,qasm,width){
    const twoQubitGates=(qasm.match(/^(?:cx|cu1)\b/gm)||[]).length;
    const item={id,qasm,width,twoQubitGates,counts:{}};
    job.circuits.push(item);return item;
  }
  function measured(request,external,index,map,histogram,size=request.circuits.length){
    const item=request.circuits[index],row=external?.circuits?.[index];
    if(external?.format!==bundleFormat||external.method!==request.method||external.shots!==request.shots||
       !Array.isArray(external.circuits)||external.circuits.length!==size||
       JSON.stringify(external.system)!==JSON.stringify(request.system)||
       row?.id!==item.id||row.qasm!==item.qasm||row.width!==item.width)
      throw Error('Measurement file does not match this system and circuit ('+item.id+').');
    if(!row.counts||typeof row.counts!=='object'||Array.isArray(row.counts))throw Error('Missing counts for '+item.id);
    let total=0,rejected=0;
    for(const [word,n] of Object.entries(row.counts)){
      if(!/^[01]+$/.test(word)||word.length!==item.width||!Number.isSafeInteger(n)||n<0||n>request.shots)
        throw Error('Invalid bit string or count at '+item.id);
      total+=n;
      if(map){
        const i=map[parseInt(word,2)];
        if(i===undefined)rejected+=n;else histogram[i]+=n;
      }
    }
    if(total!==request.shots||total===rejected)throw Error('Check shot total and valid outcomes at '+item.id);
    return {counts:row.counts,rejected};
  }
  globalThis.Quantum = Object.freeze({ run, fromCounts, circuit, job, addCircuit, measured });
})();
