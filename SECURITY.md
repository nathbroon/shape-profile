# Data handling and security

The short version: structures typed into this application never leave the
browser, and the browser itself enforces that rather than being asked nicely.

## What runs where

Everything runs client-side in JavaScript and WebAssembly: conformer handling,
the shape and pharmacophore overlay, descriptors, depictions, the MCS and
R-group decomposition, and all scoring. There is no application server, no
API, no account and no database. Closing the tab ends the session.

## What the page loads

Only files from its own origin:

* the application's HTML, CSS and JavaScript
* `vendor/RDKit_minimal.wasm` (RDKit, compiled to WebAssembly)
* `vendor/openchemlib-full.js` — fetched only when the user pastes structures
  that need 3D coordinates generating
* `data/<library>.confs.json` — only for the library the user selects

No CDN, no fonts, no analytics, no error reporting, no telemetry, no cookies.

## What the page sends

Nothing. The application makes no outbound request of any kind after load.
This is enforced by a Content-Security-Policy with `connect-src 'self'`,
delivered both as a `<meta>` element in `index.html` and, in the supplied nginx
configuration, as an HTTP header. A structure entered into the query box cannot
be transmitted to another host, by the application or by anything injected into
it, because the browser will refuse the connection.

The full policy is:

```
default-src 'self'; script-src 'self' 'wasm-unsafe-eval';
style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:;
font-src 'self'; connect-src 'self'; worker-src 'self' blob:;
object-src 'none'; base-uri 'none'; form-action 'none';
frame-ancestors 'self'
```

`'wasm-unsafe-eval'` is required to compile WebAssembly; it does not permit
`eval()` of JavaScript. `'unsafe-inline'` applies to styles only, not scripts.

### Verifying it yourself

1. Open DevTools → Network, run a search, and confirm every request is to the
   application's own origin.
2. Or: load the page, disconnect the machine from the network, and keep
   working. Everything except the first load of a library pack still functions.
3. Or: serve the application from a host with no outbound route at all.

The *runs locally* button in the header shows the same information in the
application.

## What is stored on the machine

One `localStorage` entry, `shape-profile:v1`, holding the property profile,
settings, pane sizes, the selected library and the last query text, so the tool
reopens where the user left it. The *reset settings and profile* button clears
it. Nothing is written anywhere else; exports are ordinary file downloads the
user initiates.

## Dependency surface

Three vendored libraries, all BSD-3-Clause, listed with versions in
`THIRD-PARTY.md`. They are committed to the repository rather than fetched at
build or run time, so a deployment can be reviewed and hashed as a fixed set of
files. There is no package manager step, no build pipeline and no generated
code in the served application.

## Reproducibility and audit

Every run records its full provenance — application and RDKit versions, the
query, the library and its conformer depth, every weight and bound of the
property profile, and the timing. It is visible under *run details*, written
into the exported SDF as a `run_provenance` tag, summarised in the CSV header,
and downloadable as a complete JSON report alongside the scores.

## Reporting a problem

Open an issue at https://github.com/nathbroon/shape-profile/issues, or contact
nathan@croftware.com. Please do not include confidential structures in a
report; a public example that reproduces the behaviour is enough.
