# Structure recovery audit: ORexp and IRexp

All counts are measured on the released Hugging Face files and on the PMC article texts behind them. Raw numbers are in `results.json`.

## 1. Result

Most missing structures are printed in the article, right next to the measurement. The extractor missed the heading, or damaged the name.
Reading the whole compound entry and accepting a name only when its structure matches the printed HRMS or elemental formula gives:

| | Released | Verified gain | After |
|---|---:|---:|---:|
| ORexp, Tier A records | 22,578 | +7,303 new structures, +587 re-checks | 30,468 (+35%) |
| ORexp, Tier A structures | 22,279 | +7,182 | 29,461 (+32%) |
| ORexp, enantiomer pairs in Tier A | 663 | +170 | 833 |
| ORexp, structure and solvent units at 589 nm | 21,676 | +7,041 | 28,717 |
| ORexp, scaffolds in Tier A | 7,216 | +2,463 | 9,679 |
| IRexp, records with a structure | 96,973 | +36,713 | 133,686 (+38%) |
| IRexp, distinct structures not in IRexp before | | +34,356 | |

The last four ORexp rows leave out the 587 re-checked records. Nothing released was changed.

**Precision.** The gains are candidates until a person audits them.

| Check | Result |
|---|---|
| Blind test on released Tier A, heading rule | 13,941 of 13,964 identical InChIKeys (99.8%) |
| Blind test on released Tier A, label rule | 12,093 of 12,143 (99.6%) |
| Blind test on IRexp tier A and B text structures | 5,424 of 5,462 (99.3%) and 20,111 of 20,502 (98.1%) |
| New ORexp records read against the article, three random draws | 109 of 115 correct (94.8%, 95% CI 89 to 98) |
| New IRexp records read against the article | 20 of 20 correct |

The blind tests are optimistic, because released Tier A rows are the easy ones. The 115 reads are the fairer figure, but the rules were
tightened after each draw. Five of the six errors belong to classes that are now excluded; one is an inconsistent name by the authors.
These reads are a machine-assisted pre-audit, not a human audit.

**Weakest part of the gain.** 563 of the 7,303 records take their structure from PubChem, COCONUT or NPAtlas by name. Where the same entry also
prints an IUPAC name, the database agrees on the skeleton in 56 of 59 cases but on full stereochemistry in only 45. Keep these in Tier B, or
flag them, until they are audited. The other 6,740 come from names printed in the article.

## 2. Baselines

The figures in the brief describe the internal table of 89,870 records. The public files hold 81,542; the other 8,328 are published as identifiers only.

| | Internal table (brief) | Public files (verified) |
|---|---:|---:|
| Records | 89,870 | 81,542 |
| With SMILES | 31,532 | 28,390 |
| Tier A | 25,205 | 22,578 |
| No SMILES | 58,338 | 53,152 |
| ... named | 21,526 | 20,230 |
| ... label only | 13,670 | 12,300 |
| ... neither | 23,142 | 20,622 |
| SMILES but not Tier A | 6,327 | 5,812 |

The withheld records can go through the same code from the internal table. Rfexp and ECDexp were not available here, so this report has no measured number for them.

## 3. Why records have no structure

### 3.1 Named but unresolved (20,230)

Each record is in exactly one class, by a fixed rule order (`taxonomy.py`). I read about 90 examples; roughly one in ten could sit in a neighbouring class.

| Class | Records | % | Verified Tier A | Examples |
|---|---:|---:|---:|---|
| Trivial or natural-product name | 8,234 | 40.7 | 480 | Sinulolide G; Hygrocin N; Xylasporin C; Chitonoidoside K1; Talaropolyketone A |
| Clean systematic name OPSIN rejects | 5,615 | 27.8 | 395 | 7β,15,18-Trihydroxyabieta-8,11,13-triene; 4-Methoxyphenyl 3,4-O-isopropylidene-β-D-fucopyrano-2-uloside |
| Spacing, hyphen or OCR damage | 3,175 | 15.7 | 677 | `...6-Obenzyl-2-deoxy-D-galactopyranoside`; `3-aH-[1,3]dioxolo`; `(7 ′′ R)-7 ′′ -Ethoxyoleuropein` |
| Derivative of a parent OPSIN lacks | 1,635 | 8.1 | 54 | 11-O-(3-Bromobenzoyl)ambelline; 4β-...-4-deoxypodophyllotoxin; 1-deoxynojirimycins |
| Axial or planar chirality, phanes | 584 | 2.9 | 107 | (Ra)-7-Chloro-9-(4-fluoronaphthalen-1-yl)-...acridin-10-ium |
| Peptide shorthand | 389 | 1.9 | 108 | Fmoc-L-Thr-L-Ala-OH; Boc-Val-Val-OtBu; Cyclo(-Boc-L-Ala-Bn-Gly-) |
| Protecting-group shorthand | 222 | 1.1 | 11 | N-Boc-protected (R)-3-methyl-2-(4-methylphenylsulfonimidoyl)pyridine |
| Trailing "or ...", label, salt | 158 | 0.8 | 40 | ...acrylamide or (5aR)-5a-C-(...)methyl isofagomine |
| Relative, racemic, mixture | 123 | 0.6 | 3 | (2-S\*,4-S\*)-4-Amino-N-(4-methoxybenzyl)-... |
| Prose or a class word | 75 | 0.4 | 15 | Diastereomer 1; Dimer F; fractions of sugar |
| Truncated or unbalanced | 20 | 0.1 | 4 | (+)-(11bS)-N-cyclohexyl-...dinaphtho[2,1-d |

Eight examples per class are in `results.json`. Classes with a structure can still be "not verified", for example when stereo is incomplete.

Three expected quick wins turned out small: "or" aliases and other trailing text (158), peptides (389) and protecting groups (222) cover under 4% of the named rows.
Natural-product names cover 41%, and most of them are in no open database: 18,493 of the 20,230 rows had no name hit at all.

### 3.2 All unresolved records, after recovery (53,152)

| Situation | Named | Label only | Neither |
|---|---:|---:|---:|
| Verified, stereo complete (352 of these through a chiral axis) | 1,894 | 1,823 | 3,938 |
| A structure, but below Tier A grade | 1,159 | 622 | 1,496 |
| Literature value quoted for comparison | 451 | 269 | 868 |
| Parsed names nearby; mass data disagree, are ambiguous or absent | 2,886 | 3,108 | 4,564 |
| A name-like span that does not parse | 7,794 | 2,075 | 3,696 |
| No systematic name in the entry (trivial name, label or scheme only) | 6,045 | 4,398 | 6,056 |
| Text not available | 1 | 5 | 4 |

"Neither" was the largest hidden pool: ordinary IUPAC headings the extractor skipped, typically unlabelled or far above the [α] value in SI files.
**33,978 unresolved records still have a molecular formula printed in their entry.** Any new structure source can be checked against it automatically.

### 3.3 Has a structure but is not Tier A (5,812)

Exclusive buckets, tested in this order.

| Bucket | Records | To Tier A | How |
|---|---:|---:|---|
| Unassigned stereocentre | 3,066 | 34 | full stereo printed elsewhere in the article; 2,153 names carry no descriptor at all |
| Literature value | 840 | 0 | correctly excluded |
| PubChem name without formula match | 665 | 335 | formula found in the full entry |
| HRMS formula mismatch | 559 | 218 | false mismatch: adduct, or a neighbour's formula |
| No tetrahedral stereocentre | 497 | 0 | biaryls without a descriptor, helicenes, and achiral compounds |
| Opposite signs for one structure | 142 | 0 | needs a decision per pair |
| Racemic or relative name | 28 | 0 | correctly excluded |
| CIP mismatch, other | 15 | 0 | |

## 4. Recovery modules

`prototype_recovery.py` runs them all. A structure counts as verified only if mass data in the same entry match; conflicts between modules are dropped (39 records).

| Module | Verified Tier A records | Evidence and limits |
|---|---:|---|
| Heading re-read from the article text | 5,686 | 99.8% blind; main source of the gain |
| Name repair and OPSIN | 574 | line-end hyphens, `3-aH`, small-capital D/L, ester hyphens, uniform (R,R) |
| Natural-product names in PubChem, COCONUT, NPAtlas | 563 | stereo weak, see section 1 |
| Label to name within one article | 373 | 99.6% blind |
| Peptide parser | 107 | 90 of 90 agree with OPSIN on spelled-out names |

Kept out of the total:

- **Axial chirality: 352 verified records.** OPSIN 2.10 (November 2026) reads Ra/Sa and M/P. RDKit confirmed the printed descriptor for 436 of 666 names, contradicted 79, and 151 had none that could be checked. Only confirmed axes are counted.
- **No mass data in the entry: 924 records.** Tier A rules would accept them, but 2 of 14 I read were wrong. Do not promote them.

### Ideas that did not hold up

- **NCBI `elink` is not a goldmine.** 2,942 of 8,134 articles have PMC to PubChem links, about three compounds each. Publisher-deposited links exist for one article. Choosing the only linked compound with the right formula is right in 58 of 89 blind cases.
- **Copying a structure to the same label in the same paper** reaches 85 label-only rows, plus 86 from IRexp, and is right in only 1,953 of 2,348 blind tests (83%). Reading the name next to the label is the version that works.
- **ChEMBL label plus formula** is accurate (52 of 54 exact) but covers 104 ORexp articles; about 200 records.

## 5. IRexp and the ion-transport table

The same rule, with the band list in place of the [α] value, placed 122,476 of 133,973 structureless IRexp records in the text and verified 36,713.
Of these, 4,558 were quarantined before; treat them as a separate batch.

The printed names also test IRexp's image-derived structures:

| IRexp structures read from images | Compared | Identical | Same skeleton |
|---|---:|---:|---:|
| Tier B (formula matched) | 9,041 | 79% | 94% |
| Tier D | 5,105 | 59% | 73% |

A formula match does not protect stereochemistry. In tier B, 1,867 image-derived structures disagree with the printed name.

| Overlap | Count |
|---|---:|
| Articles in both ORexp and IRexp | 3,781 |
| Shared (article, InChIKey) pairs | 4,234 |
| Shared (article, label) pairs | 1,964 |
| [α] and IR band list from the same compound entry | 27,992 links, 25,564 ORexp records |
| ... with mass data in the entry | 25,256 |
| ... with NMR text stored in IRexp | 10,424 |
| ... where neither side has a structure yet | 13,288 |

The ion-transport table (13,466 rows, 1,880 articles) shares no article with ORexp and 13 with IRexp. Its materials are formulas, not molecule names, so this pipeline does not help it.

## 6. Quality bugs worth fixing now

1. **Line-end hyphens are deleted** in `normalize()` (`rebuild_withheld.py`, and presumably the extractor). `2-\nmethyl` becomes `2methyl`, `tri-O-\nbenzyl` becomes `tri-Obenzyl`. At least 260 released names show it. Keep the hyphen and let OPSIN choose.
2. **A stray hyphen before fusion letters** (`3-aH`, `4-a'S`) appears in 376 released names. All 376 are unresolved.
3. **OPSIN 2.10 reads `α-d-` in sugar names as deuterium.** On raw names it changes or loses 37 released structures. Upper-case D/L first and reject isotopes the name does not announce.
4. **OPSIN 2.10 drops chiral axes from plain SMILES without warning.** Use extended SMILES, or both enantiomers of a BINOL get one flat structure.
5. **58 Tier A records carry a net negative charge and no counter-ion.** The eleven I read are misread or truncated esters, acids and amides. They and 33 other suspects are in `tier_a_suspects.csv`, including 23 where the entry heading gives a different structure; not every suspect is an error.
6. **The formula check sees too little text.** Using the full entry fixes 553 records (section 3.3).

## 7. Next steps, ranked

| # | Step | Expected yield | Precision risk | What it touches |
|---|---|---|---|---|
| 1 | Human audit of 200 new records, then release the text-first rule in ORexp and IRexp | +7,303 and +36,713 | low; the audit decides | extractor and tier rules |
| 2 | Fix the six bugs above and rebuild | +587 records, 58 or more errors removed | very low | normaliser, OPSIN wrapper, checks |
| 3 | In IRexp, let printed names overrule image-derived stereo; mark the rest "constitution only" | corrects up to 1,867 tier B and 2,108 tier D records | lowers risk | tier rules |
| 4 | OCSR on main-text figures, gated by label and formula | 2,400 to 3,900 skeletons, 1,300 to 2,600 with drawn stereo | stereo high: Tier B only | GPU batch job, new structure source |
| 5 | Language model as proposer for the 33,978 records with a printed formula | not tested | low if every guard stays | prompt, plus the existing verifier |
| 6 | Give OPSIN the missing parents (oleanane, ursane, lupane, podophyllotoxin, nojirimycin) | part of 1,635 records | low, testable against PubChem | OPSIN resource file; can go upstream |

**Step 4 in numbers.** In 59 random articles (170 figures), 53 of 220 records (24%, CI 19 to 30) had a drawn structure whose label and formula both matched;
32 (15%, CI 10 to 20) had all stereocentres drawn. The yields scale this to the 12,881 labelled main-text records with a formula. In one article, three stereoisomers were read as one structure.
OCSR wins where text has no name: natural products and scheme-only intermediates. Where a name is printed, text wins.

**Step 5, how.** The model never outputs a structure. It repairs a name or picks the heading; OPSIN builds the structure; formula, charge, axis and stereo checks decide.

## 8. Ideas for papers and benchmarks

1. **One entry, many measurements.** 27,992 compound entries already join [α] and IR, 25,256 with mass data. Built from the entry instead of from each property, one extraction pass would feed ORexp, IRexp, Rf and ECD together. This is the strongest dataset paper here, and it raises structure coverage for every property at once.
2. **A chirality control.** IR and NMR cannot tell enantiomers apart; [α] must flip sign. With 833 enantiomer pairs, a joint benchmark can test that a model keeps one output fixed and inverts the other.
3. **Atropisomers.** 352 [α] values with a confirmed axis. SMILES and standard InChI lose the axis, so string and 2D-graph models cannot separate the enantiomers. A small, hard, new test set.
4. **Stereo reading from real figures.** 14,146 IRexp image-derived structures paired with the printed name. Full agreement of only 59 to 79% makes stereochemistry the open gap.
5. **Damaged names with known answers.** 677 broken names with verified structures, plus thousands that can be made by reversing the known defects: a test set for name-to-structure tools and language models.
6. **Isomer-proof verification.** A formula cannot separate isomers. Pair each entry with same-formula decoys and score whether NMR and IR text can reject them. That would become the next guard for this pipeline.
7. **A noise floor for [α].** 2,428 literature values are quoted beside new measurements. Matched pairs would show how well laboratories reproduce each other, which bounds what any model can reach.

## 9. Reproduce

```bash
pip install rdkit pandas pyarrow duckdb aiohttp
python fetch_text.py main ids_main.txt WORK/txt && python fetch_text.py si ids_si.txt WORK/txt   # needs pdftotext
python prototype_recovery.py WORK        # all stages; the docstring lists the inputs
python taxonomy.py WORK
python irexp_recovery.py WORK
python crosslinks.py WORK ion_transport_open.csv
```

`ocsr_pilot.py` needs its own environment (MolDetect, MolScribe, easyocr). The `elink`, ChEMBL and DOI tests were one-off runs; only their results are kept. Article text is cached locally and not redistributed.

**Limits.** Formula checks cannot catch isomers. Entry boundaries are rules, so a value next to a two-isomer heading can still go wrong. The [α] value itself was not re-checked.
