# Validation

This application reimplements Gaussian shape and pharmacophore overlay in
JavaScript, because RDKit's own implementation (`rdShapeAlign`) is not part of
the WebAssembly build. Reimplementation needs evidence, so the scoring is
checked against RDKit directly and the checks are in the repository and
re-runnable.

## What is being compared

`rdShapeAlign` is RDKit's port of shape-it (Silicos-it): atom-centred Gaussian
volumes, a pharmacophore ("colour") term, and Tanimoto-style overlap scores.
The browser engine (`js/shape.js`, `js/chem.js`) computes the same quantities.

Two separate questions are tested, because they fail in different ways:

1. **Scoring** — given the *same pose*, does this engine produce the same
   numbers as RDKit?
2. **End to end** — allowed to find its own pose, does it rank a library the
   same way RDKit does?

## 1. Scoring, on identical poses

`tools/tune_colour.py` aligns each probe with RDKit, then scores the resulting
pose with the browser's feature definitions and Gaussian parameters.

| feature set | Spearman vs RDKit | mean absolute difference |
| --- | --- | --- |
| **shipped** (`js/chem.js`) | **0.999** | **0.001** |
| earlier definitions | 0.881 | 0.030 |
| RDKit `BaseFeatures.fdef` families | 0.504 | 0.148 |

146 pairs from the NCI diverse set. The colour model is effectively exact; the
third row is there to record that RDKit's shape colour features are *not* the
BaseFeatures pharmacophore definitions, which is the obvious thing to assume.

## 2. Feature assignment

`tools/colour_audit.py` reads RDKit's own colour points out of `ShapeInput`
(it exposes every point it scores, with a type code and an alpha) and compares
them atom by atom with what the browser's SMARTS produce. Over 200 molecules
from the NCI diverse set:

| feature | RDKit | matched | extra | missed |
| --- | --- | --- | --- | --- |
| donor | 234 | 234 | 0 | 0 |
| acceptor | 619 | 613 | 0 | 6 |
| anion | 35 | 34 | 1 | 1 |
| cation | 71 | 59 | 8 | 12 |
| ring centroid | 323 | 304 | 19 | 19 |

The ring disagreements are fused systems where both engines place one feature
per ring but pick different member sets; the counts match exactly.

Three findings from that audit are worth recording, because they are not what
the documentation implies:

* RDKit's default colour set has **no hydrophobe feature**.
* The ring feature is placed on **every ring**, not only aromatic ones.
* Fluorine is **not** treated as an acceptor, and the colour Gaussian alpha is
  exactly **2.0**.

## 3. End to end

`tools/validate_vs_rdkit.py` gives both engines the same query pose and the
same conformer ensembles, lets each find its own alignment, and correlates the
results.

| library | shape | colour | combined 3D | top-10 overlap |
| --- | --- | --- | --- | --- |
| CDK2 fragments (47) | 0.958 | 0.863 | 0.928 | 9/10 |
| NCI diverse (295) | 0.985 | 0.854 | 0.987 | 7/10 |

Spearman correlations. These are lower than the scoring test because they
measure the pose search as well: two optimisers maximising the same function
can settle in different local optima on near-symmetric molecules. The pose is
optimised on raw overlap volumes, as RDKit does — optimising weighted
Tanimotos instead pulls poses noticeably off RDKit's and was the cause of an
earlier discrepancy.

## Re-running the checks

```bash
pip install rdkit playwright numpy && python -m playwright install chromium
python -m http.server 8899 &                 # serve the app locally
python tools/tune_colour.py nci_diverse_300 150
python tools/colour_audit.py nci_diverse_300 200
python tools/validate_vs_rdkit.py cdk2_fragments
python tools/test_browser.py                 # interface smoke test
```

`.github/workflows/validate.yml` runs the same checks on every push.

## Known limitations

* **The query gets one conformer.** Library compounds are searched over their
  full ensemble; a query given as SMILES is embedded once. For a flexible
  query that is the weakest assumption in the pipeline.
* **Conformer generators differ.** Bundled libraries carry RDKit ETKDG+MMFF
  ensembles; structures pasted into the browser are embedded with OpenChemLib.
  A compound scored against itself therefore lands near, but not exactly on,
  1.00 (0.997 on the CDK2 set).
* **No protonation or tautomer handling.** Cation and anion features are
  assigned from the input structure as drawn; there is no pH model.
* **Stereochemistry** comes from the input. Undefined centres are embedded as
  the generator chooses, silently.
* **Scores are overlaps, not energies.** A high shape Tanimoto says two
  volumes match, not that a pose is bound or that a compound is active.
* Elements with no van der Waals radius in the shape model (most metals) are
  skipped and reported in the run status.
