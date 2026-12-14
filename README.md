# Shape &amp; Profile

Overlay a compound library on a query molecule in 3D — Gaussian shape plus
pharmacophore ("colour") similarity — and rank the hits against an **editable
property profile** rather than on shape alone.

It runs entirely in your browser — built for desktop Chrome, usable on a
phone. No install, no server, no upload: the structures never leave the
machine. Open the page and press *Align &amp; rank*.

**[Open the app →](https://nathbroon.github.io/shape-profile/)**

![ranked hits](docs/web-hits.png)

## What it does

```
score_3d   = (shape + w_colour * colour) / (1 + w_colour)
property   = weighted mean (or geometric mean) of per-property desirabilities
combined   = weighted or geometric mean of score_3d and property
```

Pure shape screening returns the compounds that fill the same volume, which in
a congeneric series is most of them. Each property here carries a trapezoidal
desirability function — zero outside the hard bounds, one between the ideal
bounds, linear in between — so a profile is a set of soft requirements rather
than a filter that throws compounds away. Sliders and bounds re-rank the table
instantly; only the 3D work needs a new run.

The profile is edited as curves, not numbers: drag the shoulders of each
desirability function and watch the ranking move. Behind every curve is a
histogram of where the library actually sits, so you can see whether a bound
is cutting into the set or floating above it.

Because any single weighting is arbitrary, the app also flags the **Pareto
front** on (3D similarity, property desirability): the compounds nothing else
beats on one axis without giving something up on the other. The trade-off tab
plots that directly.

![trade-off](docs/web-tradeoff.png)

The second tab turns the ranked hits into an **R-group table**: it finds the
MCS over the top hits (or takes a core SMARTS you give it), decomposes against
it, and summarises every substituent at every position by the mean scores of
the compounds carrying it — SAR read against shape and properties at once.

![R-group view](docs/web-rgroups.png)

## Using it

1. **Query** — SMILES, or paste a 3D molblock to use an experimental pose as
   the reference.
2. **Library** — one of the bundled sets, or paste/load your own SMILES.
3. **Alignment** — conformers per molecule, how much the optimiser weighs
   colour against shape while fitting the pose, and search effort.
4. **Scoring** — how much colour counts inside the 3D score, then how 3D and
   the profile trade off. `geometric` is the harsh option: failing either side
   cannot be bought back on the other.
5. **Profile** — presets (oral, lead-like, fragment, CNS-ish) as a starting
   point; edit any bound or weight, weight 0 switches a property off.
6. Click a hit card, a scatter point or an R-group card to load that pose in
   the viewer with the query in grey. Hits show as structure cards by default;
   `table view` switches to a dense sortable table. Export aligned poses as SDF
   or scores as CSV.

Properties: MW, cLogP (Crippen), TPSA, HBD, HBA, rotatable bonds, aromatic
rings, Fsp3, heavy atoms.

## How it is built

| piece | what does it |
| --- | --- |
| structures, descriptors, SMARTS, MCS, R-group decomposition | RDKit MinimalLib (WASM) |
| 3D coordinates for structures you paste | OpenChemLib |
| conformers for the bundled libraries | precomputed here with RDKit ETKDG + MMFF |
| shape and colour overlay | `js/shape.js` (this repo) |
| 3D viewer | 3Dmol.js |

RDKit's own Gaussian overlay (`rdShapeAlign`) is not in the WASM build, so the
overlay is reimplemented in JavaScript: atom-centred Gaussians (p = 2.7,
R = 1.7 Å), first-order overlap volumes, Tanimoto scoring, six pharmacophore
feature types at R = 1.0 Å, and a two-phase Nelder-Mead search over six
starting orientations in the inertial frame.

### Does it agree with RDKit?

`tools/validate_vs_rdkit.py` runs both engines on the same query pose and the
same conformers and correlates them:

| library | shape (Spearman) | colour | combined 3D | top-10 overlap |
| --- | --- | --- | --- | --- |
| CDK2 fragments (47) | 0.978 | 0.950 | 0.977 | 10/10 |
| NCI diverse (295) | 0.983 | 0.712 | 0.979 | 8/10 |

Shape tracks RDKit closely. Colour is looser because the pharmacophore
definitions are mine (they are in `js/chem.js`, readable and editable) rather
than the ones compiled into RDKit. The default weighting leans on shape.

Two more honest caveats: a SMILES query gets its 3D coordinates from
OpenChemLib while the bundled libraries carry ETKDG conformers, so a compound
scored against itself lands near 1.00 but not exactly on it (0.997 on the
CDK2 set with six conformers, 0.955 with three); and unspecified stereocentres
are embedded as whatever the generator picks.

## Speed

Bundled libraries carry six precomputed conformers each, so there is nothing to
generate at run time: 400 compounds align in a few seconds, spread over up to
eight Web Workers. Pasting your own SMILES means generating 3D coordinates in
the browser, which costs roughly half a second per molecule — fine for tens of
compounds, slow for hundreds. For big runs use the server version below.

First load pulls about 8 MB of WASM and JavaScript; OpenChemLib (another
3.5 MB) only loads if you paste structures that need coordinates. Everything
is cached after the first visit.

## Keyboard and drag-and-drop

Arrow keys (or `j` / `k`) walk down the ranked hits, loading each pose as you
go; `Enter` runs a search. Dropping a `.smi` or `.csv` file anywhere on the
page loads it as the library.

## Bundled libraries

All three ship with RDKit itself:

* `cdk2_fragments` — 47 purine-like CDK2 fragments (ZINC ids)
* `chembl_series_400` — 400 compounds of a congeneric series (ChEMBL assay
  CHEMBL2321810), where shape saturates and the profile does the work
* `nci_diverse_300` — a diverse NCI sample, where the two axes disagree

Each ships with up to six ETKDG + MMFF conformers per molecule.

To add your own: drop `name.smi` into `data/`, add an entry to
`data/libraries.json`, and run `python tools/make_conformers.py 6` to bake its
conformers.

## The server version

`server/` holds the original FastAPI application, which uses RDKit's own
`rdShapeAlign` and ETKDG directly — the one to use for thousands of compounds,
many conformers, or a headless batch screen:

```bash
cd server && pip install -r requirements.txt && ./run.sh
python server/scripts/screen.py --query "CC(=O)Nc1ccc(O)cc1" \
    --library server/data/nci_diverse_300.smi --confs 10 --out hits.csv
```

See `server/README.md`. Same scoring model, same R-group view, no browser
limits.

## Licence and credits

Built on RDKit (BSD-3), OpenChemLib (BSD-3) and 3Dmol.js (BSD-3); the shape
overlay follows the Gaussian-volume approach of Grant &amp; Pickup and the
shape-it implementation from Silicos-it. Demo structures come from the data
bundled with RDKit.
