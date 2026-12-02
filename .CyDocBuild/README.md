# Documentation sources

Open `../Documentation/Documentation.html` to read the public manual. Edit `manual/en/` and
`manual/fr/`, keeping page IDs, explicit anchors and revisions consistent across translations.
Regenerate the export instead of editing generated files.

Use Node.js 22+ and the CyDoc **0.2.0** archive bundled in `vendor/`:

```sh
cd .CyDocBuild
npm ci
npm run build
npm run check
```

Both commands regenerate and validate the manual. The wrapper rejects any other CyDoc version
and a manual version different from `core/Version.h`. Reading needs neither Node.js nor a server.

The archive is a generation-only subset packed from the official CyDoc 0.2.0 built checkout.
Library code and license are unchanged; demonstration assets and unused Python example
generators are omitted. `vendor/provenance.json` records the source commit, file list and hashes.
`package-lock.json` pins the archive bytes. Do not substitute a registry package named `cydoc`.
Reader notices live in `assets/notices/`.

Keep private verification output under `internal/` or the ignored `build/` directory. Distribute
the entire generated `Documentation/` folder. Existing `docs/` files remain technical background
and development records; they are not imported into the human reader.
