// net.js — form-finding of a hanging net by dynamic relaxation, and its
// inversion to a compression-only vault. DOM-free; the page, the tests and
// the tools all use these functions.
//
// Model. Nodes carry a lumped mass m and hang under gravity g; some are
// fixed supports. Each edge is a Hookean cable: tension T = EA (L - L0) / L0
// when L > L0 and T = 0 when slack (a cable takes no compression). The net is
// released from its plan at z = 0 and integrated forward in fictitious time:
// v <- (v + (F/m) dt) / (1 + c dt), x <- x + v dt (viscous damping, c in 1/s),
// or, with kinetic damping, v <- v + (F/m) dt, x <- x + v dt, and, whenever
// the kinetic energy falls, the last move is undone and every velocity set
// to zero. Day (1965) introduced the method and Cundall (1976) the kinetic
// form; the variant here is a one-step back-track, which is neither
// Cundall's reset in place nor Barnes's (1999) interpolation back to the
// estimated energy peak. The step is dt = 0.5 sqrt(2 min_i m_i / K_i) with
// K_i the sum of EA/L0 at node i: half the Gershgorin bound sqrt(2 m/K) on
// the central-difference stability limit of a lattice of these cables.
// Measured here the solver stops converging at between 1.8 and 3.2 times
// this step, depending on the net and the damping (README). The
// net has converged when the largest residual force |F| at any free node is
// below tol, which defaults to one thousandth of one node's weight.
//
// Inversion. z <- -z about the support plane. Every tension becomes a
// compression of the same magnitude. The vertical reaction at a support is
// unchanged; the horizontal components reverse sign, so the net's outward
// pull on its anchorage becomes the vault's inward thrust on its abutment.

export const PRESETS = ["square", "rectangle", "circle", "free"];
const DIRS = [[1, 0], [-1, 0], [0, 1], [0, -1]];

export function defaultParams() {
  return {
    preset: "square", // boundary: square, rectangle (3:2), circle, free (four corners)
    n: 12,            // nodes across the span
    span: 10,         // metres, in plan
    slack: 0.15,      // rest length = plan length * (1 + slack)
    EA: 20000,        // axial stiffness, N (strain = T / EA)
    mass: 1,          // kg per node
    g: 9.81,          // m/s^2
    c: 5,             // viscous damping, 1/s
    kinetic: false,   // kinetic damping instead of viscous
    dt: 0,            // 0: computed from the stiffest node
    tol: 0,           // 0: 1e-3 * mass * g
  };
}

// The plan grid for a preset: nodes with (x, y, fixed, i, j), edges, quads.
export function buildGrid(p) {
  const nx = p.n;
  const aspect = p.preset === "rectangle" ? 1.5 : 1;
  const ny = p.preset === "rectangle" ? Math.max(3, Math.round(p.n / aspect)) : p.n;
  const sx = p.span, sy = p.span / aspect, R = p.span / 2;
  const id = new Int32Array(nx * ny).fill(-1);
  const nodes = [];
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const x = -sx / 2 + (i * sx) / (nx - 1), y = -sy / 2 + (j * sy) / (ny - 1);
    let fixed = false;
    if (p.preset === "circle") { if (Math.hypot(x, y) > R + 1e-9) continue; }
    else if (p.preset === "free") fixed = (i === 0 || i === nx - 1) && (j === 0 || j === ny - 1);
    else fixed = i === 0 || i === nx - 1 || j === 0 || j === ny - 1;
    id[j * nx + i] = nodes.length;
    nodes.push({ x, y, fixed, i, j });
  }
  if (p.preset === "circle") {
    // a node with a missing 4-neighbour is on the ring; project it onto the circle
    for (const nd of nodes) {
      const edge = DIRS.some(([di, dj]) => {
        const ii = nd.i + di, jj = nd.j + dj;
        return ii < 0 || ii >= nx || jj < 0 || jj >= ny || id[jj * nx + ii] < 0;
      });
      if (edge) { nd.fixed = true; const r = Math.hypot(nd.x, nd.y) || 1; nd.x *= R / r; nd.y *= R / r; }
    }
  }
  const edges = [], faces = [];
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const a = id[j * nx + i]; if (a < 0) continue;
    if (i + 1 < nx && id[j * nx + i + 1] >= 0) edges.push([a, id[j * nx + i + 1]]);
    if (j + 1 < ny && id[(j + 1) * nx + i] >= 0) edges.push([a, id[(j + 1) * nx + i]]);
    if (i + 1 < nx && j + 1 < ny) {
      const b = id[j * nx + i + 1], c = id[(j + 1) * nx + i + 1], d = id[(j + 1) * nx + i];
      if (b >= 0 && c >= 0 && d >= 0) faces.push([a, b, c, d]);
    }
  }
  return { nodes, edges, faces, nx, ny, sx, sy };
}

// A state from a grid: flat typed arrays, the time step, the tolerance.
export function createState(grid, opts = {}) {
  const p = { ...defaultParams(), ...opts };
  const n = grid.nodes.length, m = grid.edges.length;
  const pos = new Float64Array(3 * n), vel = new Float64Array(3 * n), force = new Float64Array(3 * n), load = new Float64Array(3 * n);
  const fixed = new Uint8Array(n), mass = new Float64Array(n);
  grid.nodes.forEach((nd, k) => { pos[3 * k] = nd.x; pos[3 * k + 1] = nd.y; pos[3 * k + 2] = nd.z || 0; fixed[k] = nd.fixed ? 1 : 0; mass[k] = p.mass; });
  const ei = new Int32Array(m), ej = new Int32Array(m), rest = new Float64Array(m), ea = new Float64Array(m), tension = new Float64Array(m);
  const K = new Float64Array(n);
  grid.edges.forEach(([a, b, L0], e) => {
    ei[e] = a; ej[e] = b; ea[e] = p.EA;
    rest[e] = L0 !== undefined ? L0 : distance(pos, a, b) * (1 + p.slack);
    K[a] += ea[e] / rest[e]; K[b] += ea[e] / rest[e];
  });
  let dt = p.dt;
  if (!dt) { let r = Infinity; for (let k = 0; k < n; k++) if (K[k] > 0 && mass[k] / K[k] < r) r = mass[k] / K[k]; dt = 0.5 * Math.sqrt(2 * r); }
  const tol = p.tol || 1e-3 * p.mass * p.g;
  return { p, n, m, pos, vel, force, load, fixed, mass, ei, ej, rest, ea, tension, faces: grid.faces, nx: grid.nx, ny: grid.ny, sx: grid.sx, sy: grid.sy,
    dt, tol, t: 0, residual: Infinity, converged: false, ke: 0, kePrev: 0, resets: 0 };
}

export function createNet(opts = {}) {
  const p = { ...defaultParams(), ...opts };
  if (!PRESETS.includes(p.preset)) throw new Error(`unknown preset ${p.preset}`);
  return createState(buildGrid(p), p);
}

// A single hanging chain of `links` links between two supports `span` apart,
// of total rest length `length` (> span), for the catenary check.
export function createChain(opts = {}) {
  const o = { links: 80, span: 10, length: 12, EA: 1e5, mass: 1, g: 9.81, c: 4, kinetic: false, ...opts };
  const nodes = [], edges = [];
  for (let i = 0; i <= o.links; i++) nodes.push({ x: -o.span / 2 + (i * o.span) / o.links, y: 0, fixed: i === 0 || i === o.links, i, j: 0 });
  for (let i = 0; i < o.links; i++) edges.push([i, i + 1, o.length / o.links]);
  return createState({ nodes, edges, faces: [], nx: o.links + 1, ny: 1, sx: o.span, sy: 0 }, { ...o, preset: "chain", n: o.links + 1, span: o.span });
}

function distance(pos, a, b) {
  const dx = pos[3 * b] - pos[3 * a], dy = pos[3 * b + 1] - pos[3 * a + 1], dz = pos[3 * b + 2] - pos[3 * a + 2];
  return Math.sqrt(dx * dx + dy * dy + dz * dz);
}

// Forces at every node from the cables, gravity and the point loads.
// Returns the largest residual |F| at a free node.
export function computeForces(s) {
  const { n, m, pos, force, load, fixed, mass, ei, ej, rest, ea, tension, p } = s;
  force.fill(0);
  for (let e = 0; e < m; e++) {
    const a = ei[e], b = ej[e];
    const dx = pos[3 * b] - pos[3 * a], dy = pos[3 * b + 1] - pos[3 * a + 1], dz = pos[3 * b + 2] - pos[3 * a + 2];
    const L = Math.sqrt(dx * dx + dy * dy + dz * dz);
    const T = L > rest[e] ? (ea[e] * (L - rest[e])) / rest[e] : 0;   // a cable: no compression
    tension[e] = T;
    if (T === 0 || L === 0) continue;
    const f = T / L;
    force[3 * a] += f * dx; force[3 * a + 1] += f * dy; force[3 * a + 2] += f * dz;
    force[3 * b] -= f * dx; force[3 * b + 1] -= f * dy; force[3 * b + 2] -= f * dz;
  }
  let res = 0;
  for (let k = 0; k < n; k++) {
    force[3 * k] += load[3 * k]; force[3 * k + 1] += load[3 * k + 1]; force[3 * k + 2] += load[3 * k + 2] - mass[k] * p.g;
    if (fixed[k]) continue;
    const r = Math.hypot(force[3 * k], force[3 * k + 1], force[3 * k + 2]);
    if (r > res) res = r;
    else if (r !== r) res = Infinity;   // NaN: the net has diverged, and must not read as converged
  }
  return res;
}

// One step of dynamic relaxation. Computes the residual at the current
// position; if it is below tol the net is converged and nothing moves.
export function step(s) {
  const r = computeForces(s);
  s.residual = r;
  if (r < s.tol) { s.converged = true; return r; }
  s.converged = false;
  const { n, pos, vel, force, fixed, mass, dt, p } = s;
  if (p.kinetic) {
    let ke = 0;
    for (let k = 0; k < n; k++) {
      if (fixed[k]) continue;
      const a = dt / mass[k];
      vel[3 * k] += force[3 * k] * a; vel[3 * k + 1] += force[3 * k + 1] * a; vel[3 * k + 2] += force[3 * k + 2] * a;
      pos[3 * k] += vel[3 * k] * dt; pos[3 * k + 1] += vel[3 * k + 1] * dt; pos[3 * k + 2] += vel[3 * k + 2] * dt;
      ke += 0.5 * mass[k] * (vel[3 * k] ** 2 + vel[3 * k + 1] ** 2 + vel[3 * k + 2] ** 2);
    }
    if (ke < s.kePrev) {
      // a kinetic-energy peak was passed during the last move: undo it,
      // so the net sits near the peak, and start again from rest
      for (let k = 0; k < n; k++) { if (fixed[k]) continue; pos[3 * k] -= vel[3 * k] * dt; pos[3 * k + 1] -= vel[3 * k + 1] * dt; pos[3 * k + 2] -= vel[3 * k + 2] * dt; }
      vel.fill(0); s.kePrev = 0; s.resets++;
    } else s.kePrev = ke;
    s.ke = ke;
  } else {
    const damp = 1 / (1 + p.c * dt);
    for (let k = 0; k < n; k++) {
      if (fixed[k]) continue;
      const a = dt / mass[k];
      vel[3 * k] = (vel[3 * k] + force[3 * k] * a) * damp;
      vel[3 * k + 1] = (vel[3 * k + 1] + force[3 * k + 1] * a) * damp;
      vel[3 * k + 2] = (vel[3 * k + 2] + force[3 * k + 2] * a) * damp;
      pos[3 * k] += vel[3 * k] * dt; pos[3 * k + 1] += vel[3 * k + 1] * dt; pos[3 * k + 2] += vel[3 * k + 2] * dt;
    }
  }
  s.t++;
  return r;
}

// Relax until converged or the step budget is spent.
export function relax(s, maxSteps = 20000) {
  const t0 = s.t;
  while (!s.converged && s.t - t0 < maxSteps) step(s);
  if (!s.converged) s.residual = computeForces(s), (s.converged = s.residual < s.tol);
  return { steps: s.t - t0, residual: s.residual, converged: s.converged };
}

// Loads and supports. Any change wakes the net.
export function addLoad(s, k, fz, fx = 0, fy = 0) {
  s.load[3 * k] += fx; s.load[3 * k + 1] += fy; s.load[3 * k + 2] += fz; s.converged = false;
}
export function clearLoads(s) { s.load.fill(0); s.converged = false; }
export function moveNode(s, k, x, y, z = s.pos[3 * k + 2]) {
  s.pos[3 * k] = x; s.pos[3 * k + 1] = y; s.pos[3 * k + 2] = z; s.converged = false;
}
export function setFixed(s, k, on) { s.fixed[k] = on ? 1 : 0; if (on) { s.vel[3 * k] = s.vel[3 * k + 1] = s.vel[3 * k + 2] = 0; } s.converged = false; }
export function nearestNode(s, x, y, maxDist = Infinity) {
  let best = -1, bd = maxDist;
  for (let k = 0; k < s.n; k++) { const d = Math.hypot(s.pos[3 * k] - x, s.pos[3 * k + 1] - y); if (d < bd) { bd = d; best = k; } }
  return best;
}

// The report: member forces, reactions in both forms, their sum against the
// total load, and the closure error. Tension in the net is compression in
// the vault of the same magnitude: Hooke's inversion. The vault's reaction at
// a support is (-fx, -fy, +fz) of the net's: the vertical component is the
// same, the horizontal pull becomes an inward thrust of the same size.
export function report(s) {
  computeForces(s);
  const { n, m, pos, force, load, fixed, mass, ei, ej, rest, tension, p } = s;
  const members = new Array(m);
  let maxForce = 0;
  for (let e = 0; e < m; e++) {
    const L = distance(pos, ei[e], ej[e]);
    members[e] = { i: ei[e], j: ej[e], length: L, rest: rest[e], tension: tension[e], vaultForce: -tension[e] };
    if (tension[e] > maxForce) maxForce = tension[e];
  }
  const reactions = [], vaultReactions = [], reactionSum = [0, 0, 0], totalLoad = [0, 0, 0];
  let residual = 0, maxThrust = 0, diverged = false;
  for (let k = 0; k < n; k++) {
    totalLoad[0] += load[3 * k]; totalLoad[1] += load[3 * k + 1]; totalLoad[2] += load[3 * k + 2] - mass[k] * p.g;
    if (fixed[k]) {
      const R = [-force[3 * k], -force[3 * k + 1], -force[3 * k + 2]];
      reactions.push({ node: k, fx: R[0], fy: R[1], fz: R[2] });
      vaultReactions.push({ node: k, fx: -R[0], fy: -R[1], fz: R[2] });
      reactionSum[0] += R[0]; reactionSum[1] += R[1]; reactionSum[2] += R[2];
      const h = Math.hypot(R[0], R[1]); if (h > maxThrust) maxThrust = h;
    } else {
      const r = Math.hypot(force[3 * k], force[3 * k + 1], force[3 * k + 2]);
      if (r > residual) residual = r; else if (r !== r) residual = Infinity;
    }
    if (!Number.isFinite(pos[3 * k]) || !Number.isFinite(pos[3 * k + 1]) || !Number.isFinite(pos[3 * k + 2])) diverged = true;
  }
  if (!Number.isFinite(residual)) diverged = true;
  const closure = Math.hypot(reactionSum[0] + totalLoad[0], reactionSum[1] + totalLoad[1], reactionSum[2] + totalLoad[2]);
  let zmin = 0; for (let k = 0; k < n; k++) if (pos[3 * k + 2] < zmin) zmin = pos[3 * k + 2];
  return { converged: residual < s.tol, diverged, residual, steps: s.t, dt: s.dt, tol: s.tol, maxForce, maxThrust, members, reactions, vaultReactions, reactionSum, totalLoad, closure, rise: -zmin, supports: reactions.length, nodes: n, edges: m };
}

// Vault coordinates: the hanging form mirrored in the support plane z = 0.
export function vaultPositions(s) {
  const v = new Float64Array(s.pos); for (let k = 0; k < s.n; k++) v[3 * k + 2] = -v[3 * k + 2]; return v;
}

// A Wavefront OBJ of the vault (or of the hanging net with invert: false).
// Metres, z up. Quads where the grid has them, every member as a line. The
// file is checked here for vertex count and index range only; it has not
// been opened in Rhino or Blender.
export function toOBJ(s, opts = {}) {
  const invert = opts.invert !== false;
  const P = invert ? vaultPositions(s) : s.pos;
  const r = report(s);
  const out = [`# form-finding: ${invert ? "compression-only vault" : "hanging net"} by dynamic relaxation`,
    `# ${s.n} vertices, ${s.faces.length} faces, ${s.m} members; metres, z up`,
    `# preset ${s.p.preset}, converged ${r.converged}, residual ${r.residual.toExponential(3)} N, max member force ${r.maxForce.toFixed(3)} N`];
  for (let k = 0; k < s.n; k++) out.push(`v ${P[3 * k].toFixed(6)} ${P[3 * k + 1].toFixed(6)} ${P[3 * k + 2].toFixed(6)}`);
  if (s.faces.length) { out.push("g vault"); for (const [a, b, c, d] of s.faces) out.push(`f ${a + 1} ${b + 1} ${c + 1} ${d + 1}`); }
  out.push("g members");
  for (let e = 0; e < s.m; e++) out.push(`l ${s.ei[e] + 1} ${s.ej[e] + 1}`);
  return out.join("\n") + "\n";
}

// JSON of nodes, edges, forces and reactions, both forms: `reactions` are
// the hanging net's (the anchorage pulls outward and up), `vaultReactions`
// the vault's (the abutment thrusts inward and up).
export function toJSON(s) {
  const r = report(s), V = vaultPositions(s);
  return {
    model: { preset: s.p.preset, n: s.p.n, span: s.p.span, slack: s.p.slack, EA: s.p.EA, mass: s.p.mass, g: s.p.g, damping: s.p.kinetic ? "kinetic" : `viscous c=${s.p.c}`, dt: s.dt, tol: s.tol },
    result: { steps: r.steps, converged: r.converged, diverged: r.diverged, residual: r.residual, maxForce: r.maxForce, maxThrust: r.maxThrust, rise: r.rise, totalLoad: r.totalLoad, reactionSum: r.reactionSum, closure: r.closure },
    nodes: Array.from({ length: s.n }, (_, k) => ({ id: k, fixed: !!s.fixed[k], mass: s.mass[k],
      hanging: [s.pos[3 * k], s.pos[3 * k + 1], s.pos[3 * k + 2]], vault: [V[3 * k], V[3 * k + 1], V[3 * k + 2]],
      load: [s.load[3 * k], s.load[3 * k + 1], s.load[3 * k + 2]] })),
    edges: r.members,
    reactions: r.reactions,
    vaultReactions: r.vaultReactions,
  };
}

// Catenary check for a chain: fit a in z = a cosh(x/a) - a cosh(L/2a)
// (supports at z = 0, L the span) by golden-section search, and solve
// S = 2 a sinh(L/2a) for the analytic a from the chain's measured length S.
export function catenaryFit(s) {
  const xs = [], zs = []; let xmin = Infinity, xmax = -Infinity, S = 0;
  for (let k = 0; k < s.n; k++) { xs.push(s.pos[3 * k]); zs.push(s.pos[3 * k + 2]); xmin = Math.min(xmin, s.pos[3 * k]); xmax = Math.max(xmax, s.pos[3 * k]); }
  for (let e = 0; e < s.m; e++) S += distance(s.pos, s.ei[e], s.ej[e]);
  const L = xmax - xmin, h = L / 2;
  const err = (a) => { let q = 0; const c = a * Math.cosh(h / a); for (let k = 0; k < xs.length; k++) { const d = zs[k] - (a * Math.cosh(xs[k] / a) - c); q += d * d; } return q; };
  let lo = 0.05 * L, hi = 20 * L; const phi = (Math.sqrt(5) - 1) / 2;
  let c1 = hi - phi * (hi - lo), c2 = lo + phi * (hi - lo), f1 = err(c1), f2 = err(c2);
  for (let it = 0; it < 200; it++) {
    if (f1 < f2) { hi = c2; c2 = c1; f2 = f1; c1 = hi - phi * (hi - lo); f1 = err(c1); }
    else { lo = c1; c1 = c2; f1 = f2; c2 = lo + phi * (hi - lo); f2 = err(c2); }
  }
  const a = (lo + hi) / 2;
  let alo = 1e-3 * L, ahi = 1e3 * L;   // 2a sinh(L/2a) decreases in a, from infinity to L
  for (let it = 0; it < 200; it++) { const mid = (alo + ahi) / 2; if (2 * mid * Math.sinh(h / mid) > S) alo = mid; else ahi = mid; }
  const aAnalytic = (alo + ahi) / 2;
  let maxDev = 0; const c = a * Math.cosh(h / a);
  for (let k = 0; k < xs.length; k++) maxDev = Math.max(maxDev, Math.abs(zs[k] - (a * Math.cosh(xs[k] / a) - c)));
  const sag = Math.max(...zs.map((z) => -z));
  return { a, aAnalytic, maxDev, rms: Math.sqrt(err(a) / xs.length), sag, span: L, length: S };
}

// FNV-1a over the position bytes, for determinism checks.
export function hash(s) {
  const bytes = new Uint8Array(s.pos.buffer, s.pos.byteOffset, s.pos.byteLength);
  let h = 0x811c9dc5;
  for (let i = 0; i < bytes.length; i++) { h ^= bytes[i]; h = Math.imul(h, 0x01000193) >>> 0; }
  return h.toString(16).padStart(8, "0");
}
