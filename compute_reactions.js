const { sqrt } = Math;

const coords = {
  0: [0.0, 0.0],
  1: [100.0, 100.0],
  2: [100.0, 0.0],
  3: [0.0, 100.0],
};

const members = [
  [0, 2],
  [0, 1],
  [1, 2],
  [1, 3],
  [2, 3],
];

const A = Math.pow(0.002, 2); // 2 mm square cross-section area in m^2
const E = 200e9; // Young's Modulus in Pa
const nDof = 8;

function makeZeroMatrix(n) {
  return Array.from({ length: n }, () => Array(n).fill(0));
}

function addStiffness(K, i, j, ke) {
  const dofs = [2 * i, 2 * i + 1, 2 * j, 2 * j + 1];
  for (let a = 0; a < 4; a += 1) {
    for (let b = 0; b < 4; b += 1) {
      K[dofs[a]][dofs[b]] += ke[a][b];
    }
  }
}

function buildGlobalStiffness() {
  const K = makeZeroMatrix(nDof);
  for (const [i, j] of members) {
    const [x1, y1] = coords[i];
    const [x2, y2] = coords[j];
    const dx = x2 - x1;
    const dy = y2 - y1;
    const L = sqrt(dx * dx + dy * dy);
    const c = dx / L;
    const s = dy / L;
    const k = (A * E) / L;
    const ke = [
      [c * c, c * s, -c * c, -c * s],
      [c * s, s * s, -c * s, -s * s],
      [-c * c, -c * s, c * c, c * s],
      [-c * s, -s * s, c * s, s * s],
    ];
    const scaledKe = ke.map((row) => row.map((val) => val * k));
    addStiffness(K, i, j, scaledKe);
  }
  return K;
}

function gaussianElimination(A, b) {
  const n = A.length;
  const M = A.map((row) => row.slice());
  const x = b.slice();

  for (let i = 0; i < n; i += 1) {
    let pivot = i;
    for (let j = i + 1; j < n; j += 1) {
      if (Math.abs(M[j][i]) > Math.abs(M[pivot][i])) pivot = j;
    }
    if (Math.abs(M[pivot][i]) < 1e-18) {
      throw new Error('Matrix is singular or nearly singular');
    }
    [M[i], M[pivot]] = [M[pivot], M[i]];
    [x[i], x[pivot]] = [x[pivot], x[i]];
    const diag = M[i][i];
    for (let j = i; j < n; j += 1) {
      M[i][j] /= diag;
    }
    x[i] /= diag;
    for (let j = 0; j < n; j += 1) {
      if (j === i) continue;
      const factor = M[j][i];
      for (let k = i; k < n; k += 1) {
        M[j][k] -= factor * M[i][k];
      }
      x[j] -= factor * x[i];
    }
  }

  return x;
}

function solveReactions() {
  const K = buildGlobalStiffness();
  const fixed = new Set([0, 1, 6, 7]); // fully fixed left nodes 0 and 3
  const free = Array.from({ length: nDof }, (_, i) => i).filter((i) => !fixed.has(i));

  const F = Array(nDof).fill(0);
  F[5] = -1000; // downward load at node 2, y DOF

  const Kff = free.map((i) => free.map((j) => K[i][j]));
  const Ff = free.map((i) => F[i]);

  const uf = gaussianElimination(Kff, Ff);
  const u = Array(nDof).fill(0);
  free.forEach((dof, idx) => {
    u[dof] = uf[idx];
  });

  const R = Array(nDof).fill(0);
  fixed.forEach((i) => {
    let reaction = 0;
    for (let j = 0; j < nDof; j += 1) {
      reaction += K[i][j] * u[j];
    }
    reaction -= F[i];
    R[i] = reaction;
  });

  return { R, u };
}

function printResults() {
  const { R, u } = solveReactions();
  console.log('Left support reactions:');
  console.log(`Node 0: Rx = ${R[0].toFixed(6)} N, Ry = ${R[1].toFixed(6)} N`);
  console.log(`Node 3: Rx = ${R[6].toFixed(6)} N, Ry = ${R[7].toFixed(6)} N`);
  console.log(`Total left reactions: Rx = ${(R[0] + R[6]).toFixed(6)} N, Ry = ${(R[1] + R[7]).toFixed(6)} N`);
  console.log('\nFree DOF displacements:');
  const dofNames = ['u0x', 'u0y', 'u1x', 'u1y', 'u2x', 'u2y', 'u3x', 'u3y'];
  u.forEach((val, idx) => {
    if (![0, 1, 6, 7].includes(idx)) {
      console.log(`${dofNames[idx]} = ${val.toExponential(6)} m`);
    }
  });
}

printResults();
