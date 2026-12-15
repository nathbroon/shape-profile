# Third-party components

Everything bundled with this application, what it is used for, and its licence.
All three libraries are permissively licensed and are redistributed unmodified.

| Component | Version | Licence | Used for |
| --- | --- | --- | --- |
| [RDKit MinimalLib](https://github.com/rdkit/rdkit) (`@rdkit/rdkit`) | 2026.9.3 | BSD-3-Clause | structure parsing, descriptors, SMARTS matching, MCS, R-group decomposition, 2D depiction — compiled to WebAssembly |
| [OpenChemLib](https://github.com/cheminfo/openchemlib-js) | 8.21.0 | BSD-3-Clause | 3D coordinates for structures pasted by the user |
| [3Dmol.js](https://github.com/3dmol/3Dmol.js) | 2.5.5 | BSD-3-Clause | the 3D overlay viewer |

Files: `vendor/RDKit_minimal.js`, `vendor/RDKit_minimal.wasm`,
`vendor/openchemlib-full.js`, `vendor/3Dmol-min.js`. They are vendored rather
than loaded from a CDN so the application works with no outbound network and
no third-party hosts (see `SECURITY.md`).

The server-side companion in `server/` additionally uses RDKit (Python,
BSD-3-Clause), FastAPI (MIT), Uvicorn (BSD-3-Clause), Pydantic (MIT) and NumPy
(BSD-3-Clause), installed from `server/requirements.txt` rather than bundled.

## Demo data

The three bundled libraries are derived from data distributed inside the RDKit
source tree, which is BSD-3-Clause licensed:

| Library | Origin |
| --- | --- |
| `cdk2_fragments` | `rdkit/Contrib/Fastcluster/cdk2.smi` — 47 CDK2 fragments, ZINC identifiers |
| `chembl_series_1017` | `rdkit/Contrib/FreeWilson/data/CHEMBL2321810.smi` — a congeneric series from ChEMBL assay CHEMBL2321810 |
| `nci_diverse_300` | sample of `rdkit/Data/NCI/first_5K.smi` — NCI open compounds |

Conformers for these were generated with RDKit ETKDGv3 and MMFF94
(`tools/make_conformers.py`); the packs contain only structures and
coordinates.

ChEMBL data is released by the EMBL-EBI under CC BY-SA 3.0; if you redistribute
a build containing `chembl_series_1017`, attribute ChEMBL accordingly, or
remove the pack and set `libraries.showBundled` to `false` in `config.json`.

A deployment that ships only its own compounds can delete `data/*.confs.json`
and `data/libraries.json` entirely and build its own with
`tools/build_library.py`.
