# fold-lattice - Devpost Submission

## Elevator pitch

fold-lattice makes protein folding search visible: it combines replica-exchange Monte Carlo, exact small-lattice enumeration, Ramachandran analysis and mutation stress scans in a zero-dependency browser workbench. Judges can fold a chain, compare algorithms and verify tamper-evident audit exports entirely offline.

## Links

- Live Demo: [https://aariv.xyz/fold-lattice/](https://aariv.xyz/fold-lattice/)
- Repository: [https://github.com/draarivpatel-ui/fold-lattice](https://github.com/draarivpatel-ui/fold-lattice)

## 30-second judge demo script

1. **0:00-0:05** Open the live workbench and click the 1-click **Run 30s Judge Demo** button above the fold. It configures the 2D 11mer `HPPHPHPHPHH` showcase, drives the real HP comparator, renders the winning fold on the 3D stage and fills the live proof card.
2. **0:05-0:12** Read the live proof card: exact enumerated ground-state energy and state count, best heuristic energy and optimality gap, contact count, radius of gyration, mutation stress summary and the computed PASS or CHECK verdict.
3. **0:12-0:20** Scroll to the updated **HP folding comparator** table, **Folding funnel landscape** and **Residue contact map**. Click a table row or contact cell to show that the judge demo populated the same interactive engine state.
4. **0:20-0:27** In **Mutation stress scan**, point out the per-residue H to P and P to H deltas already computed by the demo, then inspect the checksummed audit preview.
5. **0:27-0:30** Click **Verify checksum** or **Tamper check** in **Audit export and self tests** to close the reproducibility loop; JSON, CSV, Markdown and **Bookmark URL** exports remain available for a deeper review.

## Inspiration

Lattice protein models are small enough to run in a browser yet rich enough to show real thermodynamic search behavior. The project was inspired by the gap between equations in a textbook and an interactive artifact that lets people see folding funnels, competing algorithms and mutation effects.

## What it does

- Folds 3D cubic-lattice chains with Metropolis Monte Carlo, simulated annealing and parallel tempering replica exchange.
- Scores conformations with either the Dill HP model or the Miyazawa-Jernigan 1996 contact potential.
- Rebuilds all-atom backbones, classifies Ramachandran regions, measures radius of gyration and exports or parses PDB text.
- Compares five seeded HP folding algorithms against exact enumeration for short chains in 2D and 3D.
- Draws folding funnel, contact map and mutation scan views, then exports checksummed JSON, CSV and Markdown audits.

## How we built it

The engine and laboratory logic are plain JavaScript modules shared by Node.js and the browser. The interface uses a hand-written canvas renderer, SVG charts, a worker-driven folding run, strict content security policy and no external packages or network resources. Node's built-in test runner exercises the same engine that the page loads.

## Challenges

The scientific core had to preserve self avoidance, occupancy consistency and exact energy accounting under every move. Exact enumeration required symmetry reduction and strict length limits to remain tractable. The browser layer also needed safe rendering, deterministic seeds, bookmark validation, formula-safe CSV output and a digest scheme that detects tampering without claiming cryptographic authorship.

## Accomplishments

- The workbench connects a visual folding run to algorithm comparison, exact ground states, mutation analysis and audit verification in one page.
- Backbone reconstruction reproduces input torsions to machine precision and supports standard PDB export.
- The comparator reports energy, contacts, H-H contacts, radius of gyration, end-to-end distance, wall time and optimality gap.
- The documented local suite contains 450 unit tests covering numerical invariants, hostile inputs, accessibility, static security properties and end-to-end folding workflows.

## What we learned

Small scientific models become much more useful when uncertainty and limits are visible in the interface. Exact enumeration is invaluable as a ground-truth oracle, but only when its length limits are explicit. Deterministic seeds and independent recounts are essential for trusting stochastic demos.

## What's next

Future work can add more benchmark presets, richer conformation comparison, additional lattice move sets and exportable reproduction archives while preserving the offline zero-dependency design.

## Artificial intelligence assistance disclosure

Artificial intelligence tooling assisted with drafting portions of this submission and with cross-checking documentation against the repository tests. A human maintainer reviewed and edited the final text. All implementation claims are grounded in checked-in source files and the verification command below.

## Local verification

```bash
npm test
```

This is the exact test command wired in `package.json`; it uses the Node.js built-in test runner and requires no package installation.
