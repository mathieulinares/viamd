# RNA Pol III tutorial: ChimeraX/PyMOL steps and their VIAMD equivalents

Original text: [original/index.md](./original/index.md). Expected values are taken from the tutorial text unless marked "from data".

Status values:
- **Works**: available in VIAMD now.
- **Built, untested**: code is in the build, not yet checked against the tutorial values.
- **Planned**: covered by a phase in progress.
- **Gap**: needs new work.

## Section: Fitting models into the 9 Å cryo-EM map (original 1643–1722)

| Step | Original (ChimeraX) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | `open clusterX_1.pdb` | Drop the cluster PDB | Structure loads | Works |
| 2 | `open PolIII_9A.mrc` | Drop `cryo-EM/PolIII_9A.mrc` on the view | Map loads and frames the structure. Double-click recentres | Works |
| 3 | `transparency #2 60` | Map isovalue and transparency | Density becomes see-through | Works |
| 4 | `hide atoms; show cartoon; color bychain` | Defaults when loading a PDB | Chains distinct. Loading a PDB on a map gives cartoon by chain, map alpha 80/255, optical density 0.0003 | Works (tested and validated by user). A PDB loaded before the map keeps the default map opacity |
| 5 | `fitmap #1 inMap #2` (local rigid fit) | Map fit > Apply best fit | Mean map value 0.0244, centroid shift about 0.04 Å (ChimeraX: 0.041 Å shift, 0.40° rotation, average 0.02439) | Works (phase 5). Reset restores the model |
| 6 | `fitmap ... resolution 9` (simulated map correlation) | Map fit > Score all models | Correlation 0.9476 over about 33,700 points (ChimeraX: 0.9476, 33,698); all models ranked in the table | Works (phase 5). Drop the map first, then the PDBs |
| 7 | Compare clusters 1–4 | Drop `clusterX_1.pdb` files together | Ensemble of models loads as frames | Works (phase 3) |

Tutorial answer: cluster1_1 gives the best fit, correlation 0.948. All clusters lie between 0.945 and 0.949.

## Section: Visualisation of docked models (original 1416–1479)

| Step | Original (ChimeraX) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | Load `clusterX_1.pdb` for all clusters | Drop several PDBs together | Models load as frames | Works (phase 3) |
| 2 | `matchmaker #2 to #1/A` (superpose on chain A) | Map fit > Superpose on chain A, then Align | Chain A C-alpha RMSD to the first model per model; Align moves the model onto it | Works (superposition). Not yet checked against ChimeraX RMSD values |
| 3 | Compare domain orientations | Visual comparison of frames | Visible per-domain differences | Works (manual) |

## Section: Satisfaction of cross-link restraints (original 1480–1642)

Each block is a set of CB–CB distances, checked against the 30 Å upper limit.

| Step | Original (ChimeraX) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | `distance /B:50@CB /F:91@CB` and the other pairs | Restraint lines drawn from the restraint file | One line per restraint | Verified in VIAMD (phase 4) |
| 2 | Read each distance | Distance shown per restraint | Matches ChimeraX within rounding | Verified in VIAMD (phase 4) |
| 3 | Judge satisfied or not | Satisfied flag against the upper limit | A 5394 CB–B 472 CB at ~65 Å and A 5394 CB–B 520 CB at ~36 Å are violated | Verified in VIAMD (phase 4) |

Expected from the tutorial text:
- C82: the 472–5394 cross-link is about 65 Å, and the 520–5394 link is about 36 Å. Both are violated.
- C34 wHTH1: all links satisfied.
- C34 wHTH2: all satisfied. Link 123–5394 sits at the 30 Å limit.
- C31: all satisfied. Three links sit at the 30 Å limit.

## Gaps to plan

- Model-score plot (Molecules tab, under the clash table): "Scan models" gives one point per model (frame), x = satisfied restraints, y = clashes between the fixed and moving chains, without moving the models. Hover a point for its name and values. Built, untested. Not in the tutorial.
- PDB-on-map defaults (cartoon by chain, map alpha 80/255, optical density 0.0003): tested and validated by user.
- Refinement gaps: clash search (Molecules tab, magenta lines, hovering a clash row highlights its atoms and thickens its line) and sortable clash and restraint tables (clashes default to overlap, descending). Hover and sort tested by user: pass. Clash search with ChimeraX-style radii (sp3 C 1.88, sp2 C 1.70, N 1.625, O 1.50/1.48, H 1.00) and an H-bond allowance of 0.4 Å on all N/O pairs. Fixed chain A against moving chains B,E on `PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb` gives 446 clashes against ChimeraX's 445 (`clashes /A restrict /B,E`). Chain groups for fixed and moving atoms (`fitmap` on moving chains only). Saving the fitted system uses the Map fit tab's "Save fitted PDB" button (writes the PDB only, not the map; TER between chains). Verified by user against `save relModel`.
- Map drop keeps the loaded system: dropping an MRC replaces only the map representations, so the PDBs stay. The map defaults (alpha, optical density) are applied when a map is dropped onto a loaded system. Map-fit scores reset when the map file changes. Tested by user ("I drop the map, alanine go away"), so not a gap. The tutorial's 1370 / 481 / 438 counts are for other stages and not checked.

## Section: PowerFit fitting (original 705–829)

| Step | Original (ChimeraX/PowerFit) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | PowerFit web server, core and C82+C34wHTH3 into the 9 Å map | External | `powerfit-PolIII-core/fit_1.pdb`, `powerfit-PolIII-C82-C34-wHTH3/fit_1.pdb` are provided | External |
| 2 | Open the PowerFit fits and the map in ChimeraX | Drop `PolIII_9A.mrc`, then the PDB | Models in the map frame | Works |

## Section: Refining the fit in ChimeraX (original 829–1170)

| Step | Original (ChimeraX) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | `transparency #1 60`, `color bychain` | Map alpha and cartoon-by-chain defaults | Density see-through, chains distinct | Works |
| 2 | `fitmap #1 inMap #3 resolution 9` (core) | Map fit > Apply best fit | Correlation 0.90 to 0.95, shift about 2.5 Å, rotation about 9° (tutorial text) | Works (phase 5). Values not yet checked |
| 3 | `fitmap` on C82+C34wHTH3 | Map fit > Apply best fit on that model | Correlation 0.93 to 0.94 (tutorial text) | Works. Values not yet checked |
| 4 | `clashes #1 restrict #2 reveal true` | Molecules tab clash search | 1370 (PowerFit), 481 (core fit), 438 (both fits) (tutorial text) | Works. Counts not yet checked for these models |
| 5 | `combine #1,2` and `save ... relModel #3` | Skipped: pre-made `PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb` | Single two-chain PDB in map frame | Replaced (user decision) |
| 6 | `fitmap #2 inMap #1 resolution 9 shift false rotate false` (score without moving) | Map fit > Score all models | Score at current position, no shift or rotation | Works (code). `Score all models` scores the coordinates as they are and does not move them. Apply best fit is the only step that moves. Not yet tested in the app |
| 7 | `matchmaker #3 to #2` | Map fit > Superpose on chain A, then Align | Superposition | Works |

## Section: Rescoring with powerfit-score (original 985–1030)

| Step | Original (command line) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | `powerfit-score PolIII_9A.mrc 9 <pdb>` (with and without `--no-laplace`) | External command-line tool | cc about 0.14 with Laplace, 0.85 without (core) (tutorial text) | External. Not in VIAMD |

## Section: DisVis accessible interaction space (original 480–590)

The DisVis report is a web page. Its 3D view shows the accessible interaction space as a density map: each voxel holds the number of restraints it satisfies (0, 1 or 2 here). The map is in the same frame as the core (`fixed_chain.pdb` matches `input-pdbs/A_PolIII-5fja-core.pdb`).

| Step | Original (DisVis web) | VIAMD | Expected | Status |
|---|---|---|---|---|
| 1 | Submit core (fixed) and C82-C34wHTH3 (scanning) with `xlinks-core-C82.txt` | External web server | Results folder `disvis/results-core-C82-C34-wHTH3` | External |
| 2 | Fixed chain shown with the accessible interaction space | Drop `disvis/results-core-C82-C34-wHTH3/fixed_chain.pdb`, then `accessible_interaction_space.mrc` | Core with the density around it | Built, untested (existing map display) |
| 3 | Switch between N levels | Map isovalue is in sigma: threshold = mean + iso × rms (mean 0.0196, rms 0.145 for this map). Use iso ≈ 5 for N ≥ 1 and iso ≈ 10 for N = 2 | Density shrinks from N ≥ 1 to N = 2 (6,549 complexes). The slider stops at 5, so N = 2 needs a typed value | Built, untested: the isovalue slider shows the threshold in map units next to σ, and its range ends at the map's largest voxel (about 13.7σ here, which reaches N = 2 at about 10σ) |
| 4 | Accessible complexes table, violation table, z-scores | DisVis tab: type the results folder, then Load (`accessible_complexes.out`, `violations.out`, `z-score.out`) | 206,910,508 / 2,734,411 / 6,549 complexes (the Complexes column for N = 0 / 1 / 2, not the Cumulative column); A5394–B472 and A5394–B520 both satisfied at N = 2 | Built, untested. The z-score columns are shown as DisVis writes them; their meaning is not labelled in the file |

Gap: the DisVis tab does not label the z-score columns, and it does not show the A5394–B472 / B520 check. Both need the DisVis documentation.

## Out of scope (external)

DISVIS, PowerFit, and the HADDOCK2.4 runs are web servers. `powerfit-score` is a command-line tool. VIAMD replaces the visualisation and local fitting only.
