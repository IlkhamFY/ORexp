// Step 2 of the explorer build: RDKit.js fingerprints and canonical SMILES.
//   cd <build dir with meta.json> && node build_fp.mjs OUT_DATA_DIR
import initRDKitModule from "@rdkit/rdkit";
import fs from "fs"; import zlib from "zlib";
const R = await initRDKitModule();
const out = process.argv[2]; fs.mkdirSync(out, {recursive: true});
const meta = JSON.parse(fs.readFileSync("meta.json"));
const S = meta.smiles.length, offs = new Uint32Array(S + 1), bits = [], pat = new Uint8Array(S * 256), can = new Array(S);
let bad = 0;
for (let k = 0; k < S; k++) {
  const m = R.get_mol(meta.smiles[k]);
  if (!m || !m.is_valid()) { bad++; offs[k + 1] = bits.length; can[k] = ""; continue; }
  const fp = m.get_morgan_fp_as_uint8array(JSON.stringify({radius: 2, nBits: 2048}));
  for (let b = 0; b < 2048; b++) if (fp[b >> 3] & (1 << (b & 7))) bits.push(b);
  offs[k + 1] = bits.length;
  pat.set(m.get_pattern_fp_as_uint8array(JSON.stringify({nBits: 2048})), k * 256);
  can[k] = m.get_smiles(); m.delete();
}
meta.can = can;
const gz = (name, buf) => { fs.writeFileSync(`${out}/${name}.gz`, zlib.gzipSync(buf, {level: 9})); console.log(name, (fs.statSync(`${out}/${name}.gz`).size / 1e6).toFixed(2), "MB"); };
gz("meta.json", Buffer.from(JSON.stringify(meta)));
gz("snippets.json", fs.readFileSync("snippets.json"));
gz("morgan.bin", Buffer.concat([Buffer.from(offs.buffer), Buffer.from(new Uint16Array(bits).buffer)]));
gz("pattern.bin", Buffer.from(pat.buffer));
fs.copyFileSync("explore.json", `${out}/explore.json`);
console.log("records", meta.id.length, "structures", S, "unparsed", bad);
