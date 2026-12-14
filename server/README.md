# Shape &amp; Profile — server version

The full-fat version: RDKit's own `rdShapeAlign` and ETKDG, no browser limits.
For the zero-install browser app see the [repository root](../README.md).

A local web app for 3D ligand-based virtual screening: overlay a library on a query
molecule with Gaussian shape + pharmacophore ("colour") similarity, and rank
the hits against an **editable property profile** rather than on shape alone.

Everything is open source — RDKit does the chemistry, FastAPI serves it,
3Dmol.js draws the overlay (bundled, so the app works with no network).

![layout](../docs/screenshot.png)

## Why the profile matters

Pure shape screening gives you the compounds that fill the same volume, which
in a congeneric series is most of them. The ranking here is a blend:

```
score_3d   = (shape + w_colour * colour) / (1 + w_colour)
property   = weighted (geometric) mean of per-property desirabilities
combined   = weighted mean, or geometric mean, of score_3d and property
```

Each property has a trapezoidal desirability function — zero outside the hard
bounds, one between the ideal bounds, linear in between — so a profile is a
set of soft requirements rather than a filter that throws compounds away. The
sliders and bounds re-rank the table instantly in the browser; only the 3D
work needs a new run.

Because any single weighting is arbitrary, the app also flags the **Pareto
front** on (3D similarity, property desirability): compounds that nothing else
beats on one axis without giving something up on the other. The scatter plot
shows the trade-off directly, orange points are the front.

## Run it

```bash
cd server
pip install -r requirements.txt
python -m uvicorn app.server:app --port 8000     # then open http://127.0.0.1:8000
```

`./run.sh` does the same thing.

## Use it

1. **Query** — paste SMILES, or paste a 3D molblock/SDF record to use an
   experimental pose as the reference (coordinates are kept as supplied; a
   SMILES query gets the lowest-energy conformer of a small ETKDG ensemble).
2. **Library** — pick a bundled set, paste SMILES/SDF, or load a file.
3. **Alignment** — conformers per molecule (the main cost), and the
   optimiser's shape/colour balance: 1.0 optimises on shape only, 0.5 weighs
   both while fitting the pose.
4. **Scoring** — set how much colour counts inside the 3D score, then how 3D
   and the profile trade off in the combined score. `geometric` is the harsh
   option: a compound that fails either side cannot be rescued by the other.
5. **Property profile** — presets (oral, lead-like, fragment, CNS-ish) as a
   starting point; edit any bound or weight, weight 0 switches a property off.
6. Click any row or scatter point to load the aligned pose in the viewer,
   with the query in grey. Export the poses as SDF or the scores as CSV.

Properties: MW, cLogP (Crippen), TPSA, HBD, HBA, rotatable bonds, aromatic
rings, Fsp3, heavy atoms, QED.

### Headless

```bash
python scripts/screen.py --query "CC(=O)Nc1ccc(O)cc1" \
    --library data/nci_diverse_300.smi --confs 10 \
    --w-property 1.5 --combine geometric \
    --out hits.csv --sdf hits.sdf --top 50
```

`--query` also accepts a path to a mol/SDF file. `--profile` takes a JSON file
in the shape returned by `/api/config`, so a house profile can live in version
control.

## R-group view

The second tab decomposes the ranked hits into a common core plus
substituents, so you can read the 3D and property scores as SAR rather than
as a list. It finds the MCS over the top *N* hits (or takes a core SMARTS you
supply), decomposes with `rdRGroupDecomposition`, and summarises every
substituent at every R position by the mean scores of the compounds carrying
it. Clicking a substituent loads the best compound that bears it into the
viewer.

Two things worth knowing:

* The core is trimmed so it never ends on a single atom of a ring — otherwise
  the decomposition cuts that ring open and the substituents come back as
  fragments with two attachment points.
* `core in ≥ fraction` is the MCS threshold: at 0.8 the core only has to be
  present in 80% of the hits, so a few outliers cannot shrink it to a single
  ring. If the core still ends up small relative to the hits, the app says so
  — a diverse hit list has no honest common scaffold.

The summary uses whatever weighting is on screen at the time, so changing the
profile and re-decomposing shows how the SAR reads under a different
objective.

## API

| endpoint | does |
| --- | --- |
| `GET /api/config` | default profile, bundled libraries |
| `POST /api/jobs` | start a run; returns a job id |
| `GET /api/jobs/{id}` | progress and ranked results |
| `GET /api/jobs/{id}/pose/{idx}` | aligned molblock for one hit |
| `POST /api/jobs/{id}/rgroups` | core + R-group summary for the ranked hits |
| `GET /api/jobs/{id}/sdf` \| `/csv` | exports |

Jobs run in a process pool and stream results as they finish, so the table
fills while the run is still going. Roughly 300 molecules × 5 conformers a
minute on two cores; it scales with cores.

## Bundled libraries

All three ship with RDKit itself, so there is nothing to download:

* `cdk2_fragments` — 47 purine-like CDK2 fragments (ZINC ids)
* `chembl_series_400` — 400 compounds of a congeneric series (ChEMBL assay
  CHEMBL2321810), where shape scores cluster and the profile does the work
* `nci_diverse_300` — a diverse NCI sample, where the two axes disagree

Drop any `name.smi` into `data/` (plus an optional `name.txt` description) and
it appears in the dropdown.

## Notes and limits

* Shape alignment is RDKit's `rdShapeAlign` — the shape-it algorithm from
  Silicos-it, Gaussian volume overlap with colour features for donor,
  acceptor, cation, anion, hydrophobe and aromatic ring.
* Conformers are the accuracy/cost dial. One conformer is a smoke test; 10–25
  is a real screen. Rigid queries need fewer.
* Alignment scores are Tanimoto-style overlaps, not energies; a high shape
  score says the volumes match, not that the pose is bound.
* Elements with no van der Waals radius in the shape model (most metals) are
  skipped and reported in the run status.
* `SP_MAX_LIBRARY` (default 3000) caps the library size, `SP_PROCESSES` the
  pool.
* Stereochemistry comes from the input SMILES; unspecified centres are
  embedded as whatever ETKDG picks, so flag them upstream if they matter.
