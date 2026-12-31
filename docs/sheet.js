// sheet.js — the found form as an SVG drawing sheet: a plan and a section,
// line weight by member force, supports marked, reactions as arrows (the
// net's anchorage pulls outward and up; the vault's abutment thrusts inward
// and up), point loads, a scale bar and a title block (project / programme / area /
// procedure / record). DOM-free: the live page, its export button and the
// Node tool draw through this one function.
import { report, vaultPositions } from "./net.js";

const INK = "#111111", INK2 = "#6b6b6b", INK3 = "#a3a3a3", RULE = "#d4d4d4", PAPER = "#ffffff", PAPER2 = "#f4f4f4", ACCENT = "#0000ee";
const FONT = "IBM Plex Mono, ui-monospace, Menlo, monospace";
const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");
const text = (x, y, s, size = 11, fill = INK, anchor = "start") =>
  `<text x="${x}" y="${y}" font-family="${FONT}" font-size="${size}" fill="${fill}" text-anchor="${anchor}">${esc(s)}</text>`;
const f2 = (v) => v.toFixed(2), f1 = (v) => v.toFixed(1);

export function wrap(s, max) {
  const lines = []; let cur = "";
  for (const w of String(s).split(" ")) {
    if (cur && (cur + " " + w).length > max) { lines.push(cur); cur = w; } else cur = cur ? cur + " " + w : w;
  }
  if (cur) lines.push(cur);
  return lines;
}

// The sheet's geometry: where the plan and the section sit and how metres
// map to pixels. The page uses the same frame to map the pointer back.
export function frame(s, opts = {}) {
  const scale = opts.scale || 36, pad = opts.pad ?? 48, margin = 1;   // px per metre; 1 m of paper around the plan
  const sx = s.sx + 2 * margin, sy = (s.sy || 0) + 2 * margin;
  const plan = { x0: pad, y0: pad, w: sx * scale, h: sy * scale, cx: -sx / 2, cy: -sy / 2 };
  const secH = Math.max(3, opts.rise || 3) * scale + 2 * margin * scale;
  const section = { x0: pad, y0: plan.y0 + plan.h + 28, w: plan.w, h: secH };
  const X = (x) => plan.x0 + (x - plan.cx) * scale;
  const Y = (y) => plan.y0 + plan.h - (y - plan.cy) * scale;   // plan: y up on paper
  const toPlan = (px, py) => [plan.cx + (px - plan.x0) / scale, plan.cy + (plan.y0 + plan.h - py) / scale];
  return { scale, pad, plan, section, X, Y, toPlan, W: plan.w + 2 * pad };
}

export function netSheet(s, opts = {}) {
  const invert = opts.invert === true, withBlock = opts.block !== false;
  const r = report(s);
  const F = frame(s, { ...opts, rise: r.rise });
  const { scale, pad, plan, section, X, Y } = F;
  const P = invert ? vaultPositions(s) : s.pos;
  // section: x across, z up on paper. Hanging: supports at the top (z = 0),
  // the net below. Vault: supports at the bottom, the crown at the top.
  const Z = (z) => invert ? section.y0 + scale + (r.rise - z) * scale : section.y0 + scale + (-z) * scale;
  const nFix = r.supports, nLoad = (() => { let c = 0; for (let k = 0; k < s.n; k++) if (s.load[3 * k + 2] !== 0 || s.load[3 * k] !== 0 || s.load[3 * k + 1] !== 0) c++; return c; })();
  const damping = s.p.kinetic ? "kinetic damping, one-step back-track variant (after Day 1965, Cundall 1976, Barnes 1999)" : `viscous damping c = ${s.p.c} 1/s`;
  const maxChars = Math.floor((plan.w - 90 - 16) / 6);
  const rows = [
    ["project", "form-finding — a hanging net relaxed to equilibrium, inverted to a compression-only vault"],
    ["programme", `${s.p.preset} boundary; ${s.n} nodes, ${nFix} supports, ${s.m} members; self-weight ${f1(s.p.mass * s.p.g)} N per node${nLoad ? ` plus ${nLoad} point load${nLoad > 1 ? "s" : ""}` : ""}`],
    ["area", `${f1(s.sx)} × ${f1(s.sy || 0)} m in plan; rise ${f2(r.rise)} m; rest length = plan length × ${1 + s.p.slack}; EA = ${s.p.EA} N`],
    ["procedure", `dynamic relaxation, ${damping}, dt = ${s.dt.toExponential(2)} s (half the Gershgorin stability bound), tolerance ${s.tol.toExponential(1)} N on the residual at any free node; ${s.t} steps; ${r.diverged ? "DIVERGED" : r.converged ? "converged" : "NOT converged"}, residual ${r.residual.toExponential(2)} N; ${invert ? "drawn inverted (vault): z mirrored, every tension a compression, horizontal reactions reversed" : "drawn hanging (net)"}`],
    ["record", `max member force ${f1(r.maxForce)} N (tension in the net, compression in the vault) / vertical reactions sum to ${f1(r.reactionSum[2])} N up against ${f1(-r.totalLoad[2])} N of load, closure ${r.closure.toExponential(1)} N / largest horizontal reaction ${f1(r.maxThrust)} N at a support (${invert ? "inward thrust on the abutment" : "outward pull on the anchorage"})`],
  ].map(([k, v]) => [k, wrap(v, maxChars)]);
  const textH = rows.reduce((h, [, lines]) => h + lines.length * 13 + 5, 0);
  const blockH = withBlock ? 40 + textH : 0;
  const W = F.W, H = section.y0 + section.h + 30 + blockH + pad / 2;

  let body = "";
  // frames
  body += `<rect x="${plan.x0 + 0.5}" y="${plan.y0 + 0.5}" width="${plan.w}" height="${plan.h}" fill="none" stroke="${RULE}"/>`;
  body += `<rect x="${section.x0 + 0.5}" y="${section.y0 + 0.5}" width="${section.w}" height="${section.h}" fill="none" stroke="${RULE}"/>`;
  body += text(plan.x0, plan.y0 - 14, `plan / ${s.p.preset} / ${invert ? "vault" : "hanging net"}`, 10, INK2);
  body += text(plan.x0 + plan.w, plan.y0 - 14, "benmicallef / form-finding / drawn by the model", 10, INK2, "end");
  body += text(section.x0, section.y0 - 8, `section / all members projected on x–z / line weight by force (max ${f1(r.maxForce)} N)`, 10, INK2);
  // support plane in the section
  body += `<line x1="${section.x0}" y1="${Z(0)}" x2="${section.x0 + section.w}" y2="${Z(0)}" stroke="${INK3}" stroke-dasharray="2 4"/>`;
  // members, plan and section, weight by force
  let slackPlan = "", slackSec = "";
  const byW = new Map();
  for (const m of r.members) {
    const a = m.i, b = m.j;
    const w = m.tension === 0 ? 0 : 0.35 + 2.4 * (m.tension / (r.maxForce || 1));
    const dp = `M${f1(X(P[3 * a]))} ${f1(Y(P[3 * a + 1]))}L${f1(X(P[3 * b]))} ${f1(Y(P[3 * b + 1]))}`;
    const ds = `M${f1(X(P[3 * a]))} ${f1(Z(P[3 * a + 2]))}L${f1(X(P[3 * b]))} ${f1(Z(P[3 * b + 2]))}`;
    if (w === 0) { slackPlan += dp; slackSec += ds; continue; }
    const key = w.toFixed(1); const cur = byW.get(key) || ["", ""]; cur[0] += dp; cur[1] += ds; byW.set(key, cur);
  }
  for (const [w, [dp, ds]] of byW) {
    body += `<path d="${dp}" stroke="${INK}" stroke-width="${w}" fill="none" stroke-linecap="round"/>`;
    body += `<path d="${ds}" stroke="${INK}" stroke-width="${w}" fill="none" stroke-linecap="round" stroke-opacity="0.75"/>`;
  }
  if (slackPlan) body += `<path d="${slackPlan}" stroke="${INK3}" stroke-width="0.5" stroke-dasharray="2 3" fill="none"/><path d="${slackSec}" stroke="${INK3}" stroke-width="0.5" stroke-dasharray="2 3" fill="none"/>`;
  // supports: squares in plan, reaction arrows in section. The arrow is the
  // reaction's x-z projection, head at the support: outward and up for the
  // hanging net, inward and up for the vault (the horizontal component
  // reverses under inversion, the vertical does not).
  const RR = invert ? r.vaultReactions : r.reactions;
  const Rmax = RR.reduce((m, q) => Math.max(m, Math.hypot(q.fx, q.fy, q.fz)), 0) || 1;
  for (const q of RR) {
    const k = q.node, px = X(P[3 * k]), py = Y(P[3 * k + 1]), sz = Z(P[3 * k + 2]);
    body += `<rect x="${f1(px - 3.5)}" y="${f1(py - 3.5)}" width="7" height="7" fill="${PAPER}" stroke="${ACCENT}" stroke-width="1.2"/>`;
    const mag = Math.hypot(q.fx, q.fy, q.fz), proj = Math.hypot(q.fx, q.fz) || 1;
    const len = 8 + 36 * (mag / Rmax);
    const ux = q.fx / proj, uz = q.fz / proj;            // unit direction in x-z, z up
    const dx = ux, dy = -uz;                              // on paper, y runs down
    const tx = px - dx * len, ty = sz - dy * len;         // tail; head at the support
    const hx = px - dx * 4, hy = sz - dy * 4, nx = -dy * 3, ny = dx * 3;   // head barbs
    body += `<path d="M${f1(tx)} ${f1(ty)}L${f1(px)} ${f1(sz)}M${f1(hx + nx)} ${f1(hy + ny)}L${f1(px)} ${f1(sz)}L${f1(hx - nx)} ${f1(hy - ny)}" stroke="${ACCENT}" fill="none" stroke-width="1.2"/>`;
  }
  // point loads: a filled dot in plan, a downward arrow in section
  for (let k = 0; k < s.n; k++) {
    const fz = s.load[3 * k + 2]; if (!fz && !s.load[3 * k] && !s.load[3 * k + 1]) continue;
    const px = X(P[3 * k]), py = Y(P[3 * k + 1]), sz = Z(P[3 * k + 2]);
    body += `<circle cx="${f1(px)}" cy="${f1(py)}" r="3.5" fill="${ACCENT}"/>`;
    body += text(px + 6, py - 4, `${f1(-fz)} N`, 8, ACCENT);
    body += `<path d="M${f1(px)} ${f1(sz - 26)}V${f1(sz - 3)}M${f1(px - 3)} ${f1(sz - 7)}L${f1(px)} ${f1(sz - 3)}L${f1(px + 3)} ${f1(sz - 7)}" stroke="${ACCENT}" fill="none" stroke-width="1.2"/>`;
  }
  // scale bar: 2 m
  const sbY = section.y0 + section.h + 18;
  body += `<line x1="${pad}" y1="${sbY}" x2="${pad + 2 * scale}" y2="${sbY}" stroke="${INK}" stroke-width="2"/>`;
  body += `<line x1="${pad + scale}" y1="${sbY - 3}" x2="${pad + scale}" y2="${sbY + 3}" stroke="${INK}" stroke-width="1"/>`;
  body += text(pad + 2 * scale + 8, sbY + 4, "2 m", 10, INK2);
  body += text(pad + plan.w, sbY + 4, `rise ${f2(r.rise)} m / ${r.diverged ? "diverged" : r.converged ? "converged" : "not converged"} / residual ${r.residual.toExponential(1)} N`, 10, INK2, "end");
  if (withBlock) {
    const ty = sbY + 36;
    body += `<line x1="${pad}" y1="${ty - 14}" x2="${pad + plan.w}" y2="${ty - 14}" stroke="${RULE}"/>`;
    let y = ty;
    for (const [k, lines] of rows) {
      body += text(pad, y, k, 10, INK2);
      lines.forEach((line, i) => { body += text(pad + 90, y + i * 13, line, 10, INK); });
      y += lines.length * 13 + 5;
    }
  }
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="form-finding sheet, ${s.p.preset}, ${invert ? "vault" : "hanging net"}, step ${s.t}">
<rect width="${W}" height="${H}" fill="${PAPER}"/>
<rect x="0.5" y="0.5" width="${W - 1}" height="${H - 1}" fill="none" stroke="${RULE}"/>
${body}
</svg>
`;
}
