const { sqrt } = Math;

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
      throw new Error('Singular matrix or zero pivot');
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
      if (factor === 0) continue;
      for (let k = i; k < n; k += 1) {
        M[j][k] -= factor * M[i][k];
      }
      x[j] -= factor * x[i];
    }
  }
  return x;
}

function buildGlobalStiffness(nodes, members, A, E) {
  const nDof = nodes.length * 2;
  const K = Array.from({ length: nDof }, () => Array(nDof).fill(0));

  for (const [i, j] of members) {
    const [x1, y1] = nodes[i];
    const [x2, y2] = nodes[j];
    const dx = x2 - x1;
    const dy = y2 - y1;
    const L = sqrt(dx * dx + dy * dy);
    const c = dx / L;
    const s = dy / L;
    const ke = [
      [c * c, c * s, -c * c, -c * s],
      [c * s, s * s, -c * s, -s * s],
      [-c * c, -c * s, c * c, c * s],
      [-c * s, -s * s, c * s, s * s],
    ];
    const k = (A * E) / L;
    const dofs = [2 * i, 2 * i + 1, 2 * j, 2 * j + 1];

    for (let a = 0; a < 4; a += 1) {
      for (let b = 0; b < 4; b += 1) {
        K[dofs[a]][dofs[b]] += ke[a][b] * k;
      }
    }
  }

  return K;
}

function getFixedDofs(nodes, boundary) {
  const fixed = new Set();
  const tol = 1e-6;
  const xMin = boundary.x_min;
  const xMax = boundary.x_max;
  const yMin = boundary.y_min;
  const yMax = boundary.y_max;

  for (let i = 0; i < nodes.length; i += 1) {
    const [x, y] = nodes[i];
    if (xMin != null && x <= xMin + tol) {
      fixed.add(2 * i);
      fixed.add(2 * i + 1);
    }
    if (xMax != null && x >= xMax - tol) {
      fixed.add(2 * i);
      fixed.add(2 * i + 1);
    }
    if (yMin != null && y <= yMin + tol) {
      fixed.add(2 * i);
      fixed.add(2 * i + 1);
    }
    if (yMax != null && y >= yMax - tol) {
      fixed.add(2 * i);
      fixed.add(2 * i + 1);
    }
  }

  return fixed;
}

function solveProblem(problem) {
  const nodes = problem.nodes;
  const members = problem.members;
  const A = Math.pow(problem.rodSide, 2);
  const E = 200e9;
  const yieldPa = problem.yieldMPa * 1e6; // yield strength is already in MPa

  const K = buildGlobalStiffness(nodes, members, A, E);
  const fixed = getFixedDofs(nodes, problem.boundary);
  const nDof = nodes.length * 2;

  const free = [];
  for (let dof = 0; dof < nDof; dof += 1) {
    if (!fixed.has(dof)) free.push(dof);
  }

  const F = Array(nDof).fill(0);
  for (const [node, fx, fy] of problem.loads) {
    F[2 * node] += fx;
    F[2 * node + 1] += fy;
  }

  const Kff = free.map((i) => free.map((j) => K[i][j]));
  const Ff = free.map((i) => F[i]);
  const uf = gaussianElimination(Kff, Ff);

  const u = Array(nDof).fill(0);
  free.forEach((dof, idx) => {
    u[dof] = uf[idx];
  });

  const R = Array(nDof).fill(0);
  for (const dof of fixed) {
    let val = 0;
    for (let j = 0; j < nDof; j += 1) {
      val += K[dof][j] * u[j];
    }
    R[dof] = val - F[dof];
  }

  const memberForces = [];
  for (const [i, j] of members) {
    const [x1, y1] = nodes[i];
    const [x2, y2] = nodes[j];
    const dx = x2 - x1;
    const dy = y2 - y1;
    const L = sqrt(dx * dx + dy * dy);
    const c = dx / L;
    const s = dy / L;
    const ui = [u[2 * i], u[2 * i + 1]];
    const uj = [u[2 * j], u[2 * j + 1]];
    const dux = uj[0] - ui[0];
    const duy = uj[1] - ui[1];
    const axial = (A * E / L) * (c * dux + s * duy);
    memberForces.push(axial);
  }

  const maxAxial = Math.max(...memberForces.map((f) => Math.abs(f)));
  const maxStress = maxAxial / A;
  const factorOfSafety = yieldPa / maxStress;

  const supportReactions = [];
  for (let i = 0; i < nodes.length; i += 1) {
    const rx = R[2 * i];
    const ry = R[2 * i + 1];
    if (fixed.has(2 * i) || fixed.has(2 * i + 1)) {
      supportReactions.push({ node: i, x: rx, y: ry, coords: nodes[i] });
    }
  }

  return { supportReactions, factorOfSafety, maxStress, memberForces };
}

async function main() {
  const url = 'http://192.168.60.104:8451/api/problem';
  const res = await fetch(url);
  if (!res.ok) {
    throw new Error(`Failed to fetch problem: ${res.status}`);
  }
  const problem = await res.json();
  const result = solveProblem(problem);

  console.log('Reaction forces at fixed support nodes:');
  for (const reaction of result.supportReactions) {
    console.log(
      `node ${reaction.node} @ (${reaction.coords[0]}, ${reaction.coords[1]}): Rx = ${reaction.x.toFixed(6)} N, Ry = ${reaction.y.toFixed(6)} N`
    );
  }
  console.log(`\nFactor of safety: ${result.factorOfSafety.toFixed(6)}`);
  console.log(`Maximum axial stress magnitude: ${(result.maxStress / 1e6).toFixed(6)} MPa`);
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
