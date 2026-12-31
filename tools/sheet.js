// Draw the sheet for a preset:  node tools/sheet.js [preset] [n] [--invert]
import { writeFileSync, mkdirSync } from "node:fs";
import { createNet, relax, addLoad } from "../docs/net.js";
import { netSheet } from "../docs/sheet.js";
const args = process.argv.slice(2);
const invert = args.includes("--invert");
const [preset = "square", n = "12"] = args.filter((a) => !a.startsWith("--"));
const s = createNet({ preset, n: Number(n) });
addLoad(s, Math.floor(s.n / 2), -5 * s.p.mass * s.p.g);   // one point load, five node-weights, near the centre
const r = relax(s, 40000);
mkdirSync("media", { recursive: true });
const file = invert ? "media/sheet-vault.svg" : "media/sheet.svg";
writeFileSync(file, netSheet(s, { invert }));
console.error(`wrote ${file} — ${preset}, ${s.n} nodes, ${r.steps} steps, converged ${r.converged}, residual ${r.residual.toExponential(2)} N`);
