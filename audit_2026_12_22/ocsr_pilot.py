"""OCSR pilot on main-text figures: does a drawn structure exist whose label AND formula match an unresolved record?

  python ocsr_pilot.py WORK_DIR FIGURES.json DETECTIONS.jsonl detect     (env with rxnscribe/MolDetect, MolScribe, easyocr)
  python ocsr_pilot.py WORK_DIR FIGURES.json DETECTIONS.jsonl score      (after prototype_recovery.py)

FIGURES.json: [[pmcid, [record_id, ...], [local image path, ...]], ...]; at most the first three figures of an article are read.
The pilot drew 60 articles at random (seed 20261223) from those with an unresolved, labelled main-text record and a printed formula."""
import collections, json, os, re, sys

work, figs, det, mode = sys.argv[1:5]
S = json.load(open(figs))


def detect():
    import numpy as np, torch, easyocr
    from PIL import Image
    load = torch.load; torch.load = lambda *a, **k: load(*a, **{**k, "map_location": "cpu", "weights_only": False})
    from huggingface_hub import hf_hub_download
    from molscribe import MolScribe
    from rxnscribe import MolDetect
    D = MolDetect(hf_hub_download("Ozymandias314/MolDetectCkpt", "coref_best_hf.ckpt"), device=torch.device("cpu"), coref=True)
    M = MolScribe(hf_hub_download("yujieq/MolScribe", "swin_base_char_aux_1m680k.pth"), device=torch.device("cpu")); O = easyocr.Reader(["en"], gpu=False, verbose=False)
    done = {json.loads(l)["img"] for l in open(det)} if os.path.exists(det) else set()
    for p, _, im in S:
        for f in im[:3]:
            if f in done: continue
            x = Image.open(f).convert("RGB"); w, h = x.size
            if max(w, h) < 900: k = 1400 / max(w, h); x = x.resize((int(w * k), int(h * k)), Image.LANCZOS); w, h = x.size
            r = D.predict_images([x], coref=True)[0]; b = r["bboxes"]
            for z in b:
                x0, y0, x1, y1 = z["bbox"]; c = x.crop((max(0, int(x0 * w) - 4), max(0, int(y0 * h) - 4), min(w, int(x1 * w) + 4), min(h, int(y1 * h) + 4)))
                if z["category"] == "[Idt]": z["text"] = " ".join(O.readtext(np.array(c.resize((c.width * 2, c.height * 2))), detail=0))
                elif z["category"] == "[Mol]" and min(c.size) > 25: z["smiles"] = M.predict_images([np.array(c)])[0].get("smiles")
            open(det, "a").write(json.dumps({"pmcid": p, "img": f, "corefs": r.get("corefs"), "bboxes": [{k: z.get(k) for k in ("category", "bbox", "text", "smiles")} for z in b]}) + "\n")


def score():
    import pickle
    import evidence as E, prototype_recovery as R
    from rdkit import Chem
    d = R.released(); en = pickle.loads((R.W / "recovery/entries.pkl").read_bytes()); G = collections.defaultdict(list); seen = set(); c = collections.Counter(); hits = []
    for l in open(det):
        x = json.loads(l); seen.add(x["pmcid"]); b = x.get("bboxes") or []; lab = collections.defaultdict(set); c["images"] += 1
        for q in x.get("corefs") or []:
            if len(q) == 2 and b[q[0]]["category"] == "[Mol]": lab[q[0]] |= {R.norm(z) for z in re.split(r"[,:;\s]+", b[q[1]].get("text") or "")}
        for i, z in enumerate(b):
            c["molecules"] += z["category"] == "[Mol]"
            if z.get("smiles") and "*" not in z["smiles"] and Chem.MolFromSmiles(z["smiles"]): c["complete structures"] += 1; G[x["pmcid"]].append((max(z["smiles"].split("."), key=len), lab[i]))
    c["articles"] = len(seen)
    for p, rec, _ in S:
        for r in rec if p in seen else ():
            c["records"] += 1; ev = en[r][2] if r in en else None
            if not ev or not ev["formulas"]: continue
            m = [s for s, l in G[p] if R.norm(d.compound_label[r]) in l and E.check(s, ev) == "match"]
            if m and len({R.info(s)[0][:14] for s in m}) == 1: i = R.info(m[0]); c["label and formula match"] += 1; c["... with every stereocentre drawn"] += len({R.info(s)[0] for s in m}) == 1 and i[2] == 0 and i[1] > 0; hits.append(dict(record_id=r, pmcid=p, label=d.compound_label[r], name=d.compound_name[r], smiles=i[3], n_unassigned=i[2]))
    import pandas as pd
    pd.DataFrame(hits).to_csv(R.W / "recovery/ocsr_pilot_hits.csv", index=False); (R.W / "recovery/results_ocsr.json").write_text(json.dumps(c, indent=1)); print(json.dumps(c, indent=1))


{"detect": detect, "score": score}[mode]()
