# Shape &amp; Profile

Overlay a compound library on a query molecule in 3D — Gaussian shape plus
pharmacophore ("colour") similarity — and rank the hits against an **editable
property profile** rather than on shape alone.

It runs entirely in your browser — built for desktop Chrome, usable on a
phone. No install, no server, no account, no upload: structures never leave the
machine, and the page carries a Content-Security-Policy that makes the browser
enforce it rather than take the claim on trust.

**[Open the app →](https://nathbroon.github.io/shape-profile/)**

| | |
| --- | --- |
| **Deploying it internally** | [DEPLOYMENT.md](DEPLOYMENT.md) — static hosting, container, air-gapped, branding and your own libraries |
| **Data handling** | [SECURITY.md](SECURITY.md) — what loads, what is stored, and how to verify nothing is sent |
| **Does it agree with RDKit?** | [VALIDATION.md](VALIDATION.md) — the comparisons, the numbers, and the known limitations |
| **Licences** | [LICENSE](LICENSE) (MIT) and [THIRD-PARTY.md](THIRD-PARTY.md) |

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
R = 1.7 Å), first-order overlap volumes, Tanimoto scoring, five pharmacophore
feature types with alpha = 2.0, and a two-phase Nelder-Mead search over six
starting orientations in the inertial frame. The pose is optimised on raw
overlap volumes rather than on Tanimotos, which is what RDKit does.

The colour model is not guesswork: RDKit's `ShapeInput` exposes every point it
scores, with a type code and an alpha, so `tools/colour_audit.py` reads its
feature assignment straight off and compares it with the SMARTS this app uses.
That comparison is how the definitions here were settled — RDKit's defaults
turn out to be donor, acceptor, cation, anion and a centroid on **every** ring
(not only aromatic ones), with no hydrophobe feature at all and fluorine not
counted as an acceptor. On a 200-molecule NCI sample the SMARTS in
`js/chem.js` reproduce RDKit's assignment for 234/234 donors, 613/619
acceptors, 34/35 anions, 59/71 cations and 323/323 ring centroids.

### Does it agree with RDKit?

`tools/validate_vs_rdkit.py` runs both engines on the same query pose and the
same conformers and correlates them:

| library | shape (Spearman) | colour | combined 3D | top-10 overlap |
| --- | --- | --- | --- | --- |
| CDK2 fragments (47) | 0.958 | 0.863 | 0.928 | 9/10 |
| NCI diverse (295) | 0.985 | 0.854 | 0.987 | 7/10 |

Those are end-to-end: each engine finds its own pose, so they measure the
pose search as much as the scoring. Scoring alone is much tighter — given
*identical* poses, `tools/tune_colour.py` puts the colour score at Spearman
0.999 against RDKit, mean absolute difference 0.001. What is left is the two
optimisers settling in different local optima on near-symmetric molecules.

Shape tracks RDKit closely and colour now follows it.

Two more honest caveats: a SMILES query gets its 3D coordinates from
OpenChemLib while the bundled libraries carry ETKDG conformers, so a compound
scored against itself lands near 1.00 but not exactly on it (0.997 on the
CDK2 set with six conformers, 0.955 with three); and unspecified stereocentres
are embedded as whatever the generator picks.

## Speed

Bundled libraries carry up to ten precomputed conformers each, so there is
nothing to generate at run time: the 1017-compound series aligns in about five
seconds on eight cores, a few hundred compounds in under two. Pasting your own SMILES means generating 3D coordinates in
the browser, which costs roughly half a second per molecule — fine for tens of
compounds, slow for hundreds. For big runs use the server version below.

First load pulls about 8 MB of WASM and JavaScript; OpenChemLib (another
3.5 MB) only loads if you paste structures that need coordinates. Everything
is cached after the first visit.

## Working in it

* Arrow keys (or `j` / `k`) walk down the ranked hits, loading each pose as you
  go; `Enter` runs a search.
* Drop a `.smi` or `.csv` file anywhere on the page to load it as the library.
* Drag the dividers to resize the panes; double-click one to reset it.
* Your profile, settings, query and pane sizes are remembered between visits —
  *reset settings and profile* at the bottom of the rail clears them.

## Screens

| | |
| --- | --- |
| ![trade-off](docs/web-tradeoff.png) | ![R-groups](docs/web-rgroups.png) |
| **Trade-off** — 3D similarity against property desirability, Pareto front in orange | **R-groups** — the top hits decomposed into a shared core, every substituent scored |

It installs as an app from Chrome's address bar (or Edge's *Apps* menu) if you
would rather have it in its own window than a tab — same files, same offline
behaviour.

## Using your own compounds

Paste or drop a few hundred SMILES straight into the page; they are embedded in
the browser at roughly half a second each. For a real collection, build a
conformer pack once on your own machine — your file is read locally and the
resulting pack is a plain JSON file you host next to the app:

```bash
python tools/build_library.py compounds.sdf --id inhouse_set \
    --name "In-house set" --confs 10
```

Then it loads instantly, like the bundled sets. A deployment can hide the demo
libraries entirely, set its own house property profiles as the defaults, and
rebrand the header, all from `config.json` — see
[DEPLOYMENT.md](DEPLOYMENT.md).

## Reproducibility

Every run records its provenance: application and RDKit versions, the query,
the library and its conformer depth, every weight and bound of the profile,
and the timing. *Run details* shows it, the exported SDF carries it as a
`run_provenance` tag, the CSV header summarises it, and a full JSON report with
every score can be downloaded alongside.

## Bundled libraries

All three ship with RDKit itself:

* `cdk2_fragments` — 47 purine-like CDK2 fragments (ZINC ids)
* `chembl_series_1017` — the full congeneric series (ChEMBL assay
  CHEMBL2321810), where shape saturates and the profile does the work
* `nci_diverse_300` — a diverse NCI sample, where the two axes disagree

Each ships with up to ten ETKDG + MMFF conformers per molecule (the app uses
five by default; raise it in the settings for flexible ligands).

To add your own: drop `name.smi` into `data/`, add an entry to
`data/libraries.json`, and run `python tools/make_conformers.py 10` to bake its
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

MIT, see [LICENSE](LICENSE). Built on RDKit, OpenChemLib and 3Dmol.js, all
BSD-3-Clause and vendored rather than loaded from a CDN — versions and demo
data provenance are in [THIRD-PARTY.md](THIRD-PARTY.md). The shape overlay
follows the Gaussian-volume approach of Grant &amp; Pickup and the shape-it
implementation from Silicos-it.
