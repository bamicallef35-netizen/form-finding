# form-finding

A hanging net relaxed to equilibrium by dynamic relaxation, then inverted to a compression-only vault. Hooke's inversion of 1675, as Gaudí and Frei Otto used it, done in code with the checks that make it worth trusting: a chain of links lands on the catenary, a symmetric net lands on a symmetric form, and the support reactions sum to the load.

**[▶ Live](https://bamicallef35-netizen.github.io/form-finding/)**: plan and section; drag a support, click the net to add a point load, invert the view, export the sheet or an OBJ. Plain HTML and native ES modules, zero dependencies.

## The precedent

Robert Hooke's anagram of 1675, printed at the end of *A Description of Helioscopes* (1676) and decoded after his death, reads *ut pendet continuum flexile, sic stabit contiguum rigidum inversum*: as hangs the flexible line, so but inverted will stand the rigid arch. Heyman makes it the opening of *The Stone Skeleton* (1995) and the basis of the whole argument: the hanging chain traces a line of pure tension, and that line turned over is a line of pure compression that a rigid arch of the same shape can carry. Gaudí used the rule in three dimensions. The hanging model for the chapel of the Colònia Güell (1898–1908) was strings weighted with shot-filled bags, photographed, and the photographs turned upside down to read the vaults; Jos Tomlow's reconstruction of it is IL 34, *Das Modell* (1989). Frei Otto's Institut für leichte Flächentragwerke at Stuttgart made hanging models and soap films a method and published it in the IL series; IL 8, *Netze in Natur und Technik* (1975), is the one on nets. Day's 1965 paper introduced dynamic relaxation, the method here: an equilibrium problem solved by integrating a damped dynamic one until it stops moving.

The modern method for the same question is Block and Ochsendorf's Thrust Network Analysis (2007), which this does not reproduce: there the plan of the network is fixed and the heights follow from force densities and the boundary; here the heights follow from a net of given rest lengths hanging under its weight, which is the Hookean route.

## The model

[`docs/net.js`](docs/net.js), DOM-free. Units are metres, kilograms, newtons and seconds.

- **The net.** Nodes with a lumped mass `m` (1 kg by default) under gravity `g`; some are fixed supports. Members are cables obeying Hooke's law, `T = EA (L − L0) / L0` when `L > L0` and `T = 0` when slack; `EA = 20000 N`. Rest lengths are the plan lengths times `1 + slack` (`slack = 0.15`), which is where the sag comes from. Loads are self-weight `m g` at every node plus optional point loads.
- **Presets.** `square` and `rectangle` (3:2) fix the whole perimeter; `circle` keeps the grid nodes inside the circle, fixes the ring and projects it onto the circle; `free` fixes the four corners only.
- **Dynamic relaxation.** Explicit integration in fictitious time. Viscous: `v ← (v + (F/m) dt) / (1 + c dt)`, `x ← x + v dt`, `c = 5 /s`. Kinetic damping: undamped steps, and whenever the kinetic energy falls, the last move is undone and every velocity set to zero. Day (1965) introduced the method and Cundall (1976) the kinetic form; what is implemented here is a one-step back-track variant, which is neither Cundall's reset of the velocities in place nor Barnes's (1999) interpolation back to the estimated energy peak (Barnes is the source for the back-tracking idea; a plain reset in place did not converge on the chain). The time step is `dt = 0.5 sqrt(2 min_i m_i / K_i)`, `K_i` the sum of `EA / L0` over the cables at node `i`: `sqrt(2 m / K)` is the Gershgorin bound on the central-difference stability limit of a lattice of these cables (the largest eigenvalue of `K/m` is at most twice the largest row sum), and the factor 0.5 is a safety factor. Measured by multiplying the default `dt` and relaxing (`createNet({preset: 'square', dt})`, 20,000-step budget; `createChain({dt})`, 200,000): the square net under viscous damping converges at 2.8 times the default step and goes non-finite at 3.2; under kinetic it converges at 1.8 and stops converging (finite, residual about 112 N) at 2.1. The chain under viscous damping converges at 1.4, does not converge at 1.8, converges slowly (32,778 steps) at 2.0 and goes non-finite at 2.1; under kinetic it converges at 1.4 and does not at 1.8. Two times the default step is the Gershgorin bound itself, and the chain, whose bound is tight, fails there. The test pins the formula. Converged when the largest residual `|F|` at any free node is below `tol = 1e-3 m g` (0.0098 N). A non-finite residual is treated as infinite, so a diverged net reports `diverged`, never `converged`.
- **Inversion.** `z ← −z` about the support plane. Every tension in the net is reported as a compression of the same magnitude in the vault. The reactions are not the same vectors: the vertical reaction at each support is unchanged, and the horizontal components reverse sign, so the hanging net's outward pull on its anchorage becomes the vault's inward thrust on its abutment, of the same magnitude. `report()` returns both (`reactions` and `vaultReactions`, the latter `(−fx, −fy, +fz)` of the former), sums the hanging reactions against the total load and reports the closure error, and reports the largest horizontal reaction at any support (`maxThrust`). Measured on the `free` preset (12 × 12, corners fixed): the corner at (−5, −5) m carries `R = (−258.10, −258.10, +353.16) N` as a net and `(+258.10, +258.10, +353.16) N` as a vault.
- **Export.** `toOBJ()` writes the vault as vertices, quad faces where the grid has them, and every member as a line, in metres with z up. The file is checked by the tests for vertex count and index range; it has not been opened in Rhino or Blender. `toJSON()` writes nodes in both forms, members with forces, and the reactions in both forms.
- **Determinism.** No randomness anywhere; the same inputs give the same floats, pinned by a hash of the positions.

The output is a drawing. **Export sheet** on the live page, and `node tools/sheet.js [preset] [n] [--invert]`, draw a plan and a section with line weight by member force, supports marked, reactions as inclined arrows (outward and up for the net, inward and up for the vault), point loads, a scale bar, and a title block in the scenario format (project / programme / area / procedure / record) that records the time step, the tolerance, the step count, the residual, the closure and the largest horizontal reaction.

![Plan and section of the hanging net, square boundary, one point load](media/sheet.svg)

![The same net on four corners, drawn inverted as a vault](media/sheet-vault.svg)

## Validation

Two of the tests are checks against things the model did not write.

- **Catenary.** A chain of 80 links, span 10 m, rest length 12 m, `EA = 1e5 N`, relaxed to the tolerance: fit `a` in `z = a cosh(x/a) − a cosh(L/2a)` by golden-section search, and solve `S = 2a sinh(L/2a)` for `a` from the chain's measured length. Measured: fitted `a = 4.6462` (viscous) and `4.6461` (kinetic), analytic `a = 4.6464`, sag 2.960 m, every node within `2.0e-4 m` (viscous) and `2.2e-4 m` (kinetic) of the fitted curve; the test demands agreement of `a` within 1 % and every node within 0.1 % of the sag, under viscous and under kinetic damping.
- **Mirror.** An 11 × 11 square net, with and without a point load at its centre, must be symmetric in `x`, in `y` and across the diagonal to `1e-7 m` after relaxation.

## Tests

```bash
npm test   # node --test, zero dependencies
```

[`test/net.test.js`](test/net.test.js) pins: convergence on every preset under both dampings within 20,000 steps; the catenary; the mirror test; equilibrium of the reactions against self-weight plus two point loads, within `tol` per free node, on every preset; the inversion, checked independently from the exported JSON alone (the vault's compressions, gravity and the mirrored point load balance at every free node to `tol`, the exported `vaultReactions` close the supports, every vault reaction thrusts toward the plan centroid while the net's pulls away from it, and the vertical components are equal); the OBJ (vertex count equals node count, every face and line index in range, every vault vertex at or above the support plane); determinism bit for bit; the time-step formula; that a diverged net reports itself diverged; and the sheet.

## What it is not

Not a structural analysis. No material strength, no thickness, no stability of a stone vault, no limit analysis, no thrust lines within a section: a vault whose middle surface is this form is in equilibrium under this load, and that is all the inversion says. Not Thrust Network Analysis: no force densities, no fixed-plan solve, no horizontal thrust distribution. Not Gaudí's model or Otto's; no string, shot or soap film, and no photograph. The chain check is against the catenary of a weightless chain with equal masses at its nodes, which approaches the continuous catenary as the links grow many; the stretch of the cables is small (maximum strain 0.49 % on the chain, measured as max force over EA) and is accounted for by fitting to the measured length. The OBJ is a file a designer can open; nothing here was fabricated.

## Sources

- Robert Hooke, *A Description of Helioscopes, and some other Instruments* (London, 1676), the anagram at the end; decoded in Richard Waller (ed.), *The Posthumous Works of Robert Hooke* (1705). As reported in Jacques Heyman, *The Stone Skeleton: Structural Engineering of Masonry Architecture* (Cambridge University Press, 1995).
- Jacques Heyman, *The Stone Skeleton: Structural Engineering of Masonry Architecture* (Cambridge University Press, 1995), chapter 1, on the hanging chain and the inverted arch.
- Jos Tomlow, *Das Modell: Antoni Gaudís Hängemodell und seine Rekonstruktion* / *The Model: Antoni Gaudí's hanging model and its reconstruction*, IL 34 (Institut für leichte Flächentragwerke, Universität Stuttgart, 1989).
- Frei Otto et al., *Netze in Natur und Technik* / *Nets in Nature and Technics*, IL 8 (Institut für leichte Flächentragwerke, Stuttgart, 1975).
- A. S. Day, "An introduction to dynamic relaxation", *The Engineer*, vol. 219 (1965), pp. 218–221.
- P. A. Cundall, "Explicit finite-difference methods in geomechanics", in *Numerical Methods in Geomechanics* (ASCE, 1976), vol. 1, pp. 132–150: kinetic damping.
- M. R. Barnes, "Form finding and analysis of tension structures by dynamic relaxation", *International Journal of Space Structures*, vol. 14, no. 2 (1999), pp. 89–104: the time step from the stiffness at a node, and kinetic damping with a back-track to the energy peak.
- Philippe Block, Thierry Ciblac and John Ochsendorf, "Real-time limit analysis of vaulted masonry buildings", *Computers & Structures*, vol. 84, nos. 29–30 (2006), pp. 1841–1852.
- Philippe Block and John Ochsendorf, "Thrust Network Analysis: a new methodology for three-dimensional equilibrium", *Journal of the International Association for Shell and Spatial Structures*, vol. 48, no. 3 (2007), pp. 167–173.

## License

MIT. See [`LICENSE`](LICENSE).
