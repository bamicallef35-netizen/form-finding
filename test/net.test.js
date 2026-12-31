import { test } from "node:test";
import assert from "node:assert/strict";
import { PRESETS, createNet, createChain, relax, report, catenaryFit, toOBJ, toJSON, addLoad, hash, step } from "../docs/net.js";
import { netSheet, frame } from "../docs/sheet.js";

const BUDGET = 20000;

test("every preset converges within the step budget, viscous and kinetic damping", () => {
  for (const preset of PRESETS) for (const kinetic of [false, true]) {
    const s = createNet({ preset, kinetic });
    const r = relax(s, BUDGET);
    assert.ok(r.converged, `${preset} ${kinetic ? "kinetic" : "viscous"}: residual ${r.residual} after ${r.steps} steps`);
    assert.ok(r.residual < s.tol);
    const rep = report(s);
    assert.ok(rep.rise > 0.5, `${preset}: the net hangs (rise ${rep.rise})`);
    for (let k = 0; k < s.n; k++) if (s.fixed[k]) assert.equal(s.pos[3 * k + 2], 0, "supports do not move");
  }
});

test("a hanging chain matches the catenary z = a cosh(x/a) - a cosh(L/2a)", () => {
  const c = createChain({ links: 80, span: 10, length: 12 });
  const r = relax(c, 200000);
  assert.ok(r.converged, `chain: residual ${r.residual} after ${r.steps} steps`);
  const f = catenaryFit(c);
  assert.ok(f.sag > 2 && f.sag < 4, `sag ${f.sag}`);
  // the fitted parameter against the one solved from the measured length S = 2a sinh(L/2a)
  assert.ok(Math.abs(f.a - f.aAnalytic) / f.aAnalytic < 0.01, `a fit ${f.a} vs analytic ${f.aAnalytic}`);
  // every node within 0.1 % of the sag of the fitted curve
  assert.ok(f.maxDev < 1e-3 * f.sag, `max deviation ${f.maxDev} m against sag ${f.sag} m`);
});

test("the same chain converges under kinetic damping to the same catenary", () => {
  const c = createChain({ links: 80, span: 10, length: 12, kinetic: true });
  const r = relax(c, 200000);
  assert.ok(r.converged, `chain kinetic: residual ${r.residual} after ${r.steps} steps`);
  const f = catenaryFit(c);
  assert.ok(Math.abs(f.a - f.aAnalytic) / f.aAnalytic < 0.01);
  assert.ok(f.maxDev < 1e-3 * f.sag);
});

test("a symmetric net gives a symmetric form, with and without a central load (mirror test)", () => {
  for (const loaded of [false, true]) {
    const s = createNet({ preset: "square", n: 11 });
    if (loaded) addLoad(s, Math.floor(s.n / 2), -5 * s.p.mass * s.p.g);   // the centre node of an 11 x 11 grid
    assert.ok(relax(s, BUDGET).converged);
    const nx = s.nx, ny = s.ny;
    const at = (i, j) => j * nx + i;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const a = at(i, j), b = at(nx - 1 - i, j), c = at(i, ny - 1 - j), d = at(j, i);
      assert.ok(Math.abs(s.pos[3 * a + 2] - s.pos[3 * b + 2]) < 1e-7, `x-mirror at ${i},${j}`);
      assert.ok(Math.abs(s.pos[3 * a + 2] - s.pos[3 * c + 2]) < 1e-7, `y-mirror at ${i},${j}`);
      assert.ok(Math.abs(s.pos[3 * a + 2] - s.pos[3 * d + 2]) < 1e-7, `diagonal at ${i},${j}`);
      assert.ok(Math.abs(s.pos[3 * a] + s.pos[3 * b]) < 1e-7, "x positions mirror");
    }
  }
});

test("reactions sum to the total load: equilibrium of the whole, with point loads", () => {
  for (const preset of PRESETS) {
    const s = createNet({ preset });
    addLoad(s, Math.floor(s.n / 2), -40);
    addLoad(s, Math.floor(s.n / 3), -15, 3, -2);
    assert.ok(relax(s, BUDGET).converged);
    const r = report(s);
    // the closure error is bounded by the residual tolerance summed over the free nodes
    const free = s.n - r.supports;
    assert.ok(r.closure < s.tol * free, `${preset}: closure ${r.closure} N, bound ${s.tol * free} N`);
    assert.ok(Math.abs(-r.totalLoad[2] - (s.n * s.p.mass * s.p.g + 55)) < 1e-9, "total load is self-weight plus the point loads");
    assert.ok(r.reactionSum[2] > 0, "reactions act upward");
    assert.ok(r.maxForce > 0);
    for (const m of r.members) { assert.ok(m.tension >= 0, "cables carry no compression"); assert.equal(m.vaultForce, -m.tension); }
  }
});

test("the inversion: the vault is in equilibrium under compression, checked from the exported geometry alone", () => {
  for (const preset of ["free", "square"]) {
    const s = createNet({ preset, n: 8 });
    addLoad(s, Math.floor(s.n / 2) + 1, -30, 4, -3);
    assert.ok(relax(s, BUDGET).converged);
    const j = toJSON(s);
    for (const nd of j.nodes) { assert.equal(nd.vault[2], -nd.hanging[2]); assert.equal(nd.vault[0], nd.hanging[0]); assert.equal(nd.vault[1], nd.hanging[1]); }
    assert.ok(j.nodes.some((nd) => nd.vault[2] > 1), "the vault rises above the supports");
    assert.equal(j.edges.length, s.m);
    assert.equal(j.reactions.length, s.n - j.nodes.filter((nd) => !nd.fixed).length);
    // Independent check: at every node of the vault, sum the exported member
    // forces (negative = compression, acting along the member away from the
    // other node) over the exported vault coordinates, add gravity and the
    // point load with its horizontal components reversed, and demand
    // equilibrium at the free nodes and the exported vaultReactions at the
    // supports. Nothing from report() is reused except the numbers under test.
    const F = j.nodes.map(() => [0, 0, 0]);
    for (const e of j.edges) {
      const a = j.nodes[e.i].vault, b = j.nodes[e.j].vault;
      const d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], L = Math.hypot(...d);
      assert.ok(e.vaultForce <= 0, "every vault member is in compression or slack");
      for (let c = 0; c < 3; c++) { const f = (e.vaultForce * d[c]) / L; F[e.i][c] += f; F[e.j][c] -= f; }
    }
    j.nodes.forEach((nd, k) => { F[k][0] -= nd.load[0]; F[k][1] -= nd.load[1]; F[k][2] += nd.load[2] - nd.mass * s.p.g; });
    const vr = new Map(j.vaultReactions.map((q) => [q.node, q]));
    let cx = 0, cy = 0; for (const nd of j.nodes) { cx += nd.vault[0]; cy += nd.vault[1]; } cx /= j.nodes.length; cy /= j.nodes.length;
    j.nodes.forEach((nd, k) => {
      if (!nd.fixed) { assert.ok(Math.hypot(...F[k]) < s.tol, `${preset}: vault node ${k} residual ${Math.hypot(...F[k])}`); return; }
      const q = vr.get(k);
      assert.ok(Math.abs(q.fx + F[k][0]) < 1e-9 && Math.abs(q.fy + F[k][1]) < 1e-9 && Math.abs(q.fz + F[k][2]) < 1e-9, `${preset}: vault reaction at ${k}`);
      assert.ok(q.fz > 0, "the abutment holds the vault up");
      // the vault's horizontal reaction is a thrust toward the plan centroid; the net's is a pull away from it
      const toC = [cx - nd.vault[0], cy - nd.vault[1]];
      if (Math.hypot(q.fx, q.fy) > 1e-6) {
        assert.ok(q.fx * toC[0] + q.fy * toC[1] > 0, `${preset}: inward thrust at ${k}`);
        const h = j.reactions.find((x) => x.node === k);
        assert.ok(h.fx * toC[0] + h.fy * toC[1] < 0, `${preset}: outward pull at ${k}`);
        assert.equal(h.fz, q.fz);
      }
    });
  }
});

test("the OBJ export is well-formed: vertex count, faces and lines in range", () => {
  for (const preset of PRESETS) {
    const s = createNet({ preset, n: 9 });
    relax(s, BUDGET);
    const obj = toOBJ(s);
    const lines = obj.split("\n");
    const v = lines.filter((l) => l.startsWith("v ")), f = lines.filter((l) => l.startsWith("f ")), l = lines.filter((x) => x.startsWith("l "));
    assert.equal(v.length, s.n);
    assert.equal(f.length, s.faces.length);
    assert.equal(l.length, s.m);
    for (const line of v) { const p = line.split(" ").slice(1).map(Number); assert.equal(p.length, 3); p.forEach((x) => assert.ok(Number.isFinite(x))); }
    for (const line of [...f, ...l]) for (const idx of line.split(" ").slice(1).map(Number)) { assert.ok(Number.isInteger(idx) && idx >= 1 && idx <= s.n, `index ${idx} in range 1..${s.n}`); }
    if (preset === "circle") { assert.ok(f.length > 0 && f.length < (s.nx - 1) * (s.ny - 1)); }
    const vz = v.map((line) => Number(line.split(" ")[3]));
    assert.ok(Math.max(...vz) > 0 && Math.min(...vz) >= -1e-12, "the vault's vertices lie at or above the support plane");
  }
});

test("determinism: the same inputs give the same positions, bit for bit", () => {
  const a = createNet({ preset: "circle", n: 10 }), b = createNet({ preset: "circle", n: 10 });
  addLoad(a, 20, -12); addLoad(b, 20, -12);
  relax(a, BUDGET); relax(b, BUDGET);
  assert.equal(hash(a), hash(b));
  assert.deepEqual(Array.from(a.pos), Array.from(b.pos));
  const c = createNet({ preset: "circle", n: 10, kinetic: true }); addLoad(c, 20, -12); relax(c, BUDGET);
  assert.notEqual(hash(a), hash(c), "a different damping path lands on a different float sequence");
  // ...but on the same form: every node within the tolerance's displacement
  for (let k = 0; k < a.n; k++) assert.ok(Math.abs(a.pos[3 * k + 2] - c.pos[3 * k + 2]) < 2e-3, `node ${k}`);
});

test("the time step is half the Gershgorin bound sqrt(2 m/K) at the stiffest node, and the net does not blow up", () => {
  const s = createNet({ preset: "square", n: 6 });
  const K = (4 * s.p.EA) / s.rest[0];   // an interior node of a uniform grid: four cables of equal rest length
  assert.ok(Math.abs(s.dt - 0.5 * Math.sqrt((2 * s.p.mass) / K)) < 1e-12);
  for (let i = 0; i < 500; i++) step(s);
  for (let k = 0; k < s.n; k++) assert.ok(Number.isFinite(s.pos[3 * k + 2]) && s.pos[3 * k + 2] > -s.p.span);
});

test("a diverged net reports itself diverged, not converged", () => {
  const ok = createNet({ preset: "square", n: 8 });
  const s = createNet({ preset: "square", n: 8, dt: ok.dt * 6 });
  const r = relax(s, 2000);
  assert.equal(r.converged, false);
  assert.ok(!Number.isFinite(r.residual) || r.residual > s.tol, "the residual is not read as zero");
  const rep = report(s);
  assert.equal(rep.diverged, true);
  assert.equal(rep.converged, false);
  assert.ok(netSheet(s).includes("diverged"));
  assert.equal(report(ok).diverged, false);
});

test("the sheet is an SVG with a plan, a section, supports, reactions, a scale bar and the title block", () => {
  const s = createNet({ preset: "rectangle", n: 8 });
  addLoad(s, Math.floor(s.n / 2), -30);
  relax(s, BUDGET);
  for (const invert of [false, true]) {
    const svg = netSheet(s, { invert });
    assert.ok(svg.startsWith("<svg") && svg.trimEnd().endsWith("</svg>"));
    for (const k of ["project", "programme", "area", "procedure", "record", "2 m", "plan /", "section /"]) assert.ok(svg.includes(`>${k}`) || svg.includes(k), k);
    assert.equal((svg.match(/<rect x="[\d.]+" y="[\d.]+" width="7" height="7"/g) || []).length, report(s).supports, "one square per support");
    assert.ok(svg.includes("30.0 N"), "the point load is labelled");
  }
  const F = frame(s);
  const [x, y] = F.toPlan(F.X(1.25), F.Y(-0.5));
  assert.ok(Math.abs(x - 1.25) < 1e-9 && Math.abs(y + 0.5) < 1e-9, "the frame maps pixels back to metres");
});
