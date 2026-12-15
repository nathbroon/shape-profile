# Deploying inside an organisation

The application is static files. There is no server component, no database and
no outbound network at run time, so deployment is a copy to a web server and
the review is of files rather than of a running service.

## What to copy

```
index.html  config.json  js/  vendor/  data/
```

Roughly 25 MB, most of it the RDKit WebAssembly build and the conformer packs.
`server/`, `tools/`, `docs/` and the Markdown files are development material
and need not be deployed.

## Options

### A static web server

Any will do. The only requirements are that `.wasm` is served as
`application/wasm` and that compression is on — the conformer packs are JSON
and compress about four to one.

A reference nginx configuration is in `deploy/nginx.conf`, including the
security headers described in `SECURITY.md`.

### Container

```bash
docker build -t shape-profile .
docker run --rm -p 8080:8080 shape-profile
```

The image is nginx plus the static files, serving on 8080 as an unprivileged
read-only payload. For a site with no registry access:

```bash
docker save shape-profile | gzip > shape-profile.tar.gz   # where there is a network
docker load < shape-profile.tar.gz                        # on the target host
```

*The image definition is supplied but has not been built in this environment —
build it once in yours before relying on it.*

### Air-gapped

Nothing is fetched at run time, so an air-gapped install is the ordinary
install. Copy the directory, serve it, done. The first page load pulls about
8 MB from your own server and then caches.

### Shared drive or SharePoint

Opening `index.html` from a `file://` path does **not** work: Web Workers and
WebAssembly require an origin. It needs an HTTP server, even a trivial one.

## Configuring a deployment

Everything a site changes lives in `config.json`; no code is edited.

```json
{
  "branding": { "title": "Shape & Profile", "organisation": "Chemistry IT",
                "accent": "#45c8bf" },
  "defaults": { "preset": "house oral", "conformers": 5, "library": "inhouse_set" },
  "libraries": { "showBundled": false, "allowPaste": true },
  "profiles": {
    "house oral": { "mw": [150, 250, 400, 500, 1], "clogp": [-0.5, 1, 3, 4.5, 1],
                    "tpsa": [20, 40, 90, 120, 1], "hbd": [null, 0, 2, 4, 0.5] }
  }
}
```

* **`profiles`** adds your own property profiles to the preset row, so the tool
  opens on your criteria rather than a generic oral profile. Each entry maps a
  property to `[min, ideal-from, ideal-to, max, weight]`; `null` means no
  penalty on that side. Keys: `mw`, `clogp`, `tpsa`, `hbd`, `hba`, `rotb`,
  `rings_ar`, `fsp3`, `heavy`.
* **`libraries.showBundled: false`** hides the demo sets so users see only your
  collections.
* **`libraries.allowPaste: false`** removes the paste and drop box, for a
  deployment that should offer curated libraries only.
* **`branding.organisation`** appears beside the product name in the header.

`config.json` is served with `no-cache`, so a change takes effect on reload.

## Your own compounds

Build a conformer pack once, on a machine of yours, from an SD file or SMILES
list. Nothing is uploaded; the script reads your file and writes a JSON pack
you host next to the application.

```bash
pip install rdkit
python tools/build_library.py /path/to/compounds.sdf \
    --id inhouse_set --name "In-house set" \
    --description "Registered compounds, Q4 2026" --confs 10
```

It writes `data/inhouse_set.confs.json` and adds the entry to
`data/libraries.json` (marked as not bundled, so it survives
`showBundled: false`). Accepts `.sdf`, `.sdf.gz`, `.smi`, `.txt`, `.csv` and
`.tsv`, and takes `--smiles-col` / `--name-col` for spreadsheets.

Rules of thumb: ten conformers per molecule costs about 11 MB per thousand
compounds, and a thousand compounds align in roughly five seconds on eight
cores. Past about 25 MB a pack becomes a slow first download — use fewer
conformers, or split the collection into several libraries.

Users can always paste or drop a few hundred structures directly, which are
embedded in the browser at about half a second each; packs exist to make large
collections instant.

## For very large collections

Beyond tens of thousands of compounds, use the FastAPI application in
`server/`, which runs RDKit's own `rdShapeAlign` and ETKDG directly with no
browser limits, and has a headless batch script (`server/scripts/screen.py`).
That one does run on a server, so the data-handling story is your server's
rather than the browser's.

## Browser support

Chrome and Edge 111+, Firefox 115+, Safari 16.4+. It needs WebAssembly, Web
Workers, WebGL and `CanvasRenderingContext2D.roundRect`. Chrome on a desktop is
the primary target and gets the most testing; the layout adapts down to a
phone, where it uses a single worker to stay within mobile memory limits.

The work is spread across up to eight Web Workers, so cores help: a
thousand-compound library takes about five seconds on eight, about twenty on
one.

## Upgrading

Replace the files and hard-reload. User settings are held in `localStorage`
under `shape-profile:v1` and survive an upgrade; a release that changes the
format will change that key rather than misread the old one. Conformer packs
are independent of the application version and need not be rebuilt.
