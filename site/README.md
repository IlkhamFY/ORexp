# ORexp explorer

Static, client-side explorer served at <https://chemai-lab.com/orexp/>. Search runs in the browser with RDKit.js;
there is no server.

Build from the released files on Hugging Face:

```bash
hf download ilkhamfy/ORexp --repo-type dataset --local-dir release
python scripts/build_site_data.py release build
cp site/build_fp.mjs site/package.json build/ && cd build && npm install && node build_fp.mjs ../site/data && cd ..
cp build/node_modules/@rdkit/rdkit/dist/RDKit_minimal.* site/
python -m http.server -d site 8000
```

- **exact + mirror image**: records of the structure, of its enantiomer (every tetrahedral centre inverted) and of
  other stereoisomers with the same constitution, with the median experimental value for each.
- **similarity**: Morgan (radius 2, 2048 bits) Tanimoto over all structures.
- **substructure**: SMILES or SMARTS, screened with RDKit pattern fingerprints.
- **source or name**: DOI, PMCID, record id or compound name.
