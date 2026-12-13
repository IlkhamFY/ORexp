# ORexp: what leaves with the article?

## 1. Executive summary

[VERIFIED] Sign transfers weakly beyond close analogs. Across 25 article folds, an oriented ligand model scored 0.662 mean AUROC versus 0.618 for mirror ECFP.

[VERIFIED] The gain held across article repeats but was inconclusive on the time split and for ordering measured mirrors. Removing same-paper neighbors erased 88.1% of achiral 5-NN's above-chance AUROC.

[VERIFIED] Three shared measurements helped when oriented relative to each query: within-pair concordance 0.724 vs 0.648 without anchors, paired difference +0.076 [0.013, 0.155].

[VERIFIED] The tested 589.3 nm response calculation got 158/300 signs right vs 189/300 for plain chiral ECFP. It fails the prespecified gate. No hybrid fit.

[HYPOTHESIS] Next, test the frozen ligand model on a genuinely new, paper- and laboratory-disjoint series, with a separate measured-pair endpoint. This would test whether the gain survives new chemistry and new reporting practices.

## 2. Environment and provenance

[VERIFIED] `git rev-parse 23e550b`, `code/inputs.py`, `results/inputs.csv`: base `23e550b3360374df6f5cd1ec096b253066ccb419`, [ORexp v0.3](https://huggingface.co/datasets/ilkhamfy/ORexp/tree/v0.3) `109132a605c87e18236ff54ab0e262f9591f342e`. Read `FIELDS.md` first. Verified all 7 data and 86 prediction manifest entries by SHA-256. Public labels only, no reconstruction. `NOTICE`, `docs/licences.md` and `LICENSE`: MIT code; CC BY 4.0 commercial compilation, mixed underlying CC terms including NC, ND and SA. Academic analysis only. Attribute through PMCID or DOI. No source excerpts or article artwork reproduced. No release, extractor or manuscript edits. All record reviews are AI audits.

[VERIFIED] Linux x86-64, four virtual Intel Xeon CPUs, 15 GiB visible RAM, 246 GiB free disk initially (`lscpu; free -h; df -h /agent`); CPU only. Python 3.12.3; `uv pip freeze` in `requirements.txt`, including RDKit 2026.9.3, pandas 3.1.2, pyarrow 26.0.1, NumPy 2.5.5, SciPy 1.18.1, scikit-learn 1.10.0, LightGBM 4.7.0 and huggingface-hub 2.7.0. From this directory run `python code/<script>.py` in [README order](README.md); H3 has additional gates below. `cache/` is disposable and not distributed. Underlying values cited as [VERIFIED] come from those commands and the named tables. [FROM PROJECT RECORDS] marks values or context not independently recovered. [HYPOTHESIS] marks interpretation, limitations, proposals and literature claims beyond the checks.

[VERIFIED] The benchmark index has 23,580 units with 2,504 withheld labels. `code/reproduce.py` verifies every selected prediction's test index against `common.split_mask` before excluding unavailable outcomes. Published predictions are rescored, not retrained; their original fits need not be public-label-only. New fits use only the 21,076 valued units. A repeated test appearance is not a new observation. Interval notation is a 95% percentile interval, conditional on the fitted models and assignments, not on another random training run. `code/stats_or.py` uses exact tie-aware ranks. Component resampling keeps linked articles together. No multiplicity correction. Same-article retrieval uses the benchmark's one representative `article` per unit, not all contributing articles.

## 3. Pre-registration log

[VERIFIED] `TZ=America/New_York git log --date=local --format='%h %ad %s' 23e550b.. -- REPORT.md results/sample.csv`, 13 December 2026, EST: 13:35:07 `91aa6a5` initial rules; 13:38:15 `13655ec` ordered sample; 13:38:53 `cc68589` H7 and H8; 13:40:51 `150b953` H9; 13:41:13 `7843f9c` H10; 13:43:38 `8fdee8a` H11; 13:45:41 `16ec00b` H3 scoring details and H4 fold isolation; 13:47:33 `998a46a` H6 sensitivity. Each extension follows earlier findings. The H3 scoring clarification followed calculation launch, before joining responses to outcomes. The gate, primary accuracy, ML comparator, sample and thresholds were already fixed. [HYPOTHESIS] This is an internal sequential research log, not independent preregistration on unseen data.

The following decisions precede outcome analysis. Use the timestamp of the first commit of this file (New York time). [FROM PROJECT RECORDS] Appendix A rules out geometry-only swaps, MAP4C, ChiDeK defaults, extra noisy tiers and generic ensembles as primary lines. No neural training. Costs below are planning assumptions [HYPOTHESIS]. Code, estimates and deviations follow separately.

Common protocol: seed 20261213, v0.3 split assignments (generate on the full index, mask unavailable labels after splitting); binary 2048-bit radius-2 Morgan for neighbor diagnostics. Repeat 0 pooled out-of-fold (OOF) unless specified; table reproduction instead averages instance metrics. Use 2,000 article-cluster bootstrap draws, paired weights on all contrasts, percentile 95% intervals, half credit for ties. Cluster by benchmark article, and for pair tasks by connected article component. No claim that conditioning establishes causality. Diagnostics and AI audit screens are descriptive, not tests of new mechanisms.

1. [HYPOTHESIS] H1: matching by structural similarity suffices. In enantiomer seeds 0 to 4 take each unit's first test appearance, only when both same- and other-paper maxima fall in the same bin [0,.4), [.4,.5), [.5,.6), [.6,.7), [.7,1]. Compare similarity-weighted achiral 5-NN (up to five available per pool) on identical queries. KEEP if in every bin of at least 300 distinct units the same minus other AUROC gap has absolute value <=.03 and CI covers zero. KILL if gap >=.08 with CI excluding zero in at least two such bins. Otherwise WEAK, including insufficient overlap. Secondary: nonempty Murcko match to each nearest neighbor; same-bin-only retrieval within both pools even when maxima differ; near-exact matched 1-NN (absolute Tanimoto difference <=.01) as equal-count control. If killed, restrict by solvent, temperature (within 3 C), concentration (factor two), magnitude (factor two, diagnostic only); author/route require source evidence. Estimate fraction of above-chance unrestricted achiral 5-NN AUROC lost on banning same-paper neighbors, not a causal fraction for trained models. Cost: two fingerprint searches.
2. [HYPOTHESIS] H2: measured magnitude >=10 degrees in absolute value, blank ee text and chloroform or methanol jointly lift article sign AUROC at least .05. Fix mirror-trained symmetrized ECFP as primary from Appendix D. KEEP at >=.05 and lower paired CI >0, KILL below .02, else WEAK. Also separate restrictions, pair endpoints, six subgroup tables and weighted increasing isotonic summaries (not predictions). Cost: rescoring only.
3. [HYPOTHESIS] H3: an ensemble response beats the best released ML comparator. Before response calculations freeze a seeded round-robin 300-unit sample across achiral maximum similarity (<.4, .4 to <.55, >=.55) and magnitude (<10, 10 to <50, >=50), first repeat folds 0 to 2 for common coverage, neutral closed-shell single components, <=30 heavy atoms and <=6 rotors. Report population coverage. Verify wavelength 589.3 nm and convention on three independent reference structures before scoring; never tune sign against test data. Prefer sTD-DFT-xTB with GFN2/ALPB weights, otherwise explicitly document a distinct fallback. Time first five, aim for >=150 in frozen order, no replacing failures. Primary accuracy vs strongest same-unit released accuracy (reselect maximum within bootstrap), AUROC, Spearman, strata including rigid (<=1 rotor), cancellation, |computed|>=50. KEEP accuracy >=.65, lower CI >=.58 and advantage >=.08 with positive lower CI. KILL if accuracy CI includes .55 and difference CI includes zero, or upper difference bound <=0. Else WEAK (including a positive gain with accuracy CI spanning .55); insufficient calibration or <150 is pilot only, no decision. Cost: gate first, then linear in successful conformers.
4. [HYPOTHESIS] H4 only after eligible non-KILL H3: nested grouped five-fold logistic regression on computed sign, signed log magnitude, mirror ECFP logit and rotors, inner grouped three-fold choice C=.1,1,10 by AUROC. KEEP >=.05 above both parents with positive paired lower bounds, KILL if neither improves, else WEAK. Cost: small CPU fits.
5. [HYPOTHESIS] H5: signed group-refractivity ordering (radius 3) beats mirror ECFP. Fixed mirror-odd logistic regression vs matched CIP ordering, single-centre breakdown, antisymmetric neighbor and achiral controls. Primary all repeat 0 folds pooled. KEEP AUROC >=.60 and >=.03 above mirror ECFP with paired lower CI >0; KILL if <=.01 above mirror ECFP (including worse), else WEAK. Report plain ECFP too. Cost: one descriptor pass and CPU fits.
6. [HYPOTHESIS] Relative sign: learn opposite vs equal on same-solvent measured mirrors, other stereoisomers and same-scaffold series inside training folds. Evaluate separately, especially nonmirror stereoisomers, against an achiral twin and disagreement probability derived from mirror ECFP. KEEP if nonmirror AUROC >=.60 and paired lower bound for improvement over both >0, KILL if <=.52 or below both, else WEAK. Cost: five small fits per variant.
7. [HYPOTHESIS] Anchoring: three other-constitution anchors, five draws per target, compare a structural vote to majority and fraction positive. KEEP if AUROC gains >=.02 over fraction with positive lower CI and also beats majority, KILL if gain <=0, else WEAK. Fixed primary: weight signs by exp(5 times chiral similarity); also achiral vote, mirror-aware vote and simple target-probability blend. Average AUROCs across draws, not probabilities. Cost: local similarities only.
8. [HYPOTHESIS] H6 optional, last: reproduce Appendix D endpoints before extrapolating. KEEP if log-linear article growth projects .70 by 25,000 articles with positive lower slope CI, KILL if slope upper bound <=0, otherwise WEAK. Do not extrapolate if original training protocol cannot be reproduced. Cost: many full fits.

### Extension before scoring any similarity subset of the mirror model

[VERIFIED] `results/models.csv` shows that the public mirror model, unlike the primary neighbor model of Appendix E, ranks signs above chance in the full article folds. [HYPOTHESIS] A result on plain neighbors cannot localize another model's signal. These tests supplement, not replace, the registered diagnostics.

9. [HYPOTHESIS] H7: mirror-trained ECFP retains information outside even moderate analog support. Use repeat 0 OOF with maximum achiral Tanimoto <.40 to any training unit, including withheld structures (no withheld labels), versus achiral ECFP on identical queries. KEEP if AUROC >=.55, CI excludes .50 above and paired lower bound vs achiral >0; KILL if <=.52 or upper CI <=.55, else WEAK. Secondary: public-only distances for Appendix E; macro within-paper AUROC on mixed-sign papers; whole-component resampling; both members of measured opposite-sign pairs far; stricter exclusion of matching nonempty scaffolds. Cost: one extra distance pass and rescoring.
10. [HYPOTHESIS] H8: local stereochemical alignment is transferable even without matching whole groups. Represent a center by the oriented exterior product of four ligand feature vectors (sparse substructure indicators including hydrogen). Unlike a single scalar ordering, a determinant allows soft ligand matching and automatically cancels indistinguishable branches. Add across centers, L2 normalize and fit zero-intercept logistic regression, C=1. Compare with the unsigned absolute feature twin and mirror ECFP on OOF repeat 0. KEEP at >=.03 advantage over mirror ECFP with positive paired lower CI; KILL if advantage <=.01, else WEAK. Secondary far stratum as H7. Cost: sparse CPU fits; stop if features too large. No tuning against test labels.

### Mechanism follow-up

[VERIFIED] The caliper control in `results/matched.csv` leaves a gap after matching achiral similarities. [HYPOTHESIS] H9: a shared local orientation, invisible to achiral similarity, accounts for most of that gap. On the same pooled caliper triples define orientation by T(chiral query, neighbor) minus T(mirrored query, neighbor) with chiral Morgan bits. For both neighbors require a nonzero contrast; invert neighbor sign when contrast is negative. KEEP if orientation correction removes >=50% of the raw AUROC gap on those triples, with positive lower bound on attenuation in AUROC units; KILL if it removes <20%; else WEAK. Report coverage and tie rate. Diagnostic only, no new training.

[HYPOTHESIS] Robustness of H7: measure every repeat and queries remote under all five assignments, using the same .40 cap and paired component CIs. These are correlated sensitivity estimates, not fresh replications or a change to the H7 rule.

### Validation of the alignment result

[VERIFIED] H8 cleared the registered gate on repeat 0 (`results/alignment.csv`). [HYPOTHESIS] H10: the contrast is robust to training assignment and the forward cutoff. Freeze H8 unchanged. Require positive mean AUROC differences from release mirror ECFP on each of article repeats 1 to 4, mean of those four differences >=.03, component-bootstrap lower bound >0 for that mean and time-split improvement with lower CI >0 (vs mean AUROC of the three released seeds) for KEEP. KILL if mean article advantage <=.01 or temporal point advantage <=0; else WEAK. These assignments reuse structures, not independent validation. Include the measured-pair and within-pair results, non-mirrors, exact mirror and equivalent-SMILES checks and a same-public-training, same-logistic-head baseline using normalized chiral Morgan count differences (radius 2, unfolded). These controls are descriptive. Cost: CPU fits only.

### Common-anchor falsifier

[VERIFIED] The secondary mirror-aligned vote is unusually strong on pair units in `results/anchors.csv`. [HYPOTHESIS] H11: it can orient actual held-out pairs with one fixed panel of three measurements per article, not just independent random draws per target. Restrict to opposite-sign mirror pairs from one paper. For each article with at least four constitutions choose three distinct constitutions uniformly, one measured unit uniformly per constitution, then test all remaining pairs. Twenty seeded panels, one shared panel per article per draw. Primary estimand: average within-pair concordance over panels, exact-zero votes receive half credit; compare to OOF mirror ECFP on the identical pairs, resampling components jointly across draws. KEEP at >=.70 with paired lower CI >0, KILL at <=.60 or upper gain bound <=0, else WEAK. Include plain chiral, achiral and sign-only controls; report abstentions. This is few-shot, not zero-shot. Cost: within-paper votes.

### Physics scoring details before any benchmark response scoring

[HYPOTHESIS] Final estimand is the registered stratified sample, one vote per successful computation, all 300 attempted regardless of earlier outcomes. Use all released comparators scored by `reproduce.py` (classification threshold strictly >0 for signed predictions, >.5 for probabilities), report H8 as a supplementary comparison. Equalities count as nonpositive for accuracy. No partial-sample decision. If H4 opens, run nested grouped CV separately within each source article fold, pooling outer predictions: this keeps every calibration example and its test set unseen by the same base predictor. A pooled random group split across source folds could feed a meta-training score fitted on a meta-test response into learning. H4 KEEP requires beating both the signed response and released mirror ECFP. The preregistered gate applies to the primary, not any exploratory subsets.

### Volume sensitivity, conditional on what is reproducible

[VERIFIED] `code/reproduce.py` recovers the released endpoint, but v0.3 has no training-size assignments or public values for 2,504 units. [HYPOTHESIS] For H6, check the 5% and 100% endpoints first, then report a public sensitivity, not an extrapolation. Nested uniform article samples on repeat 0 folds 0 to 2, fixed permutations. Approximate the workstation model with 150 trees, default leaf budget, learning rate .05, count ECFP4 plus `cond_feats`, mirror training and probability symmetrization. Include the best H5 descriptor variant by overall AUROC (antisymmetric MR neighbors) and H8. Report mean fold AUROC against log2 article count; cluster CIs conditional on this one set of training draws. No tuning to recover a paper number.

## 4. Findings

### The benchmark depends on which question is scored

[VERIFIED] `code/reproduce.py`, `results/models.csv` and `results/instances.csv`: public sign AUROC / pair AUROC / log10(1+|rotation|) MAE, averaged over instances. Pair AUROC pools units with a valued same-solvent mirror anywhere in the benchmark; it does not count pairwise wins. Article fingerprints average 25 folds, dm five, other networks three; time averages three seeds on the same test partition. Empty cells mean no selected release prediction for that task.

| Model | Random | Scaffold | Enantiomer | Article | Time |
|---|---|---|---|---|---|
| ECFP achiral | .840/.237/.275 | .761/.505/.316 | .855/.515/.276 | .538/.502/.378 | .536/.487/.383 |
| ECFP chiral | .868/.634/.274 | .783/.642/.314 | .878/.749/.274 | .567/.536/.378 | .549/.539/.381 |
| ECFP mirror | .861/.927/.276 | .771/.771/.316 | .859/.870/.277 | .618/.636/.375 | .583/.612/.378 |
| D-MPNN (dm) | .838/.560/.287 | .745/.579/.323 | .846/.671/.284 | .510/.489/.382 | |
| dmaug | | | .521/.537/.285 | | |
| Antisymmetric D-MPNN, CIP | | | .851/.829/.292 | .538/.611/.380 | |
| CheMeleon | | | .855/.670/.278 | .531/.497/.380 | |
| 3D plain | .860/.745/.299 | .774/.712/.329 | .866/.768/.294 | .522/.496/.382 | |
| 3D antisymmetric | | | .868/.844/.302 | .578/.632/.394 | |

[VERIFIED] The files distinguish `p_sign_aug` and `p_aug` from plain `p_sign` and `p_chiral`; Chemprop `signed_pred` is a signed score, not a probability. `dmaug` is not the separate end-to-end `anti` family. For each published cell `code/checks.py` gives [FROM PROJECT RECORDS] full-set estimates beside [VERIFIED] public values and differences in `results/record_comparison.csv`. Chiral ECFP excludes 2,491 random, 2,486 scaffold, 2,458 enantiomer, 12,520 article and 99 time test appearances. Examples, enantiomer seed 0: indices 15 and 16 (PMC4176394, probabilities .473 and .522), 146 (PMC6147693, .529); outcomes unavailable. `results/exclusions.csv` gives keys and examples by fold. [HYPOTHESIS] These are population comparisons, not evidence of faulty labels or training.

[VERIFIED] Appendix E's random pair result uses the narrower definition: 236 of 1,184 valued pair-unit appearances have both partners in test. Including the 948 with partners in train moves mean pair AUROC .522 to .237 for achiral, .765 to .634 for chiral and .893 to .927 for mirror ECFP. Seed 0 test/train examples: 21/20, PMC8179594 (-36.8/+26.1); 81/80, PMC6429214 (+27/-29.5); 229/228, PMC10813182 (-1.9/+1.2). `results/random_partner.csv` gives every such appearance. The definitions coincide for article and enantiomer folds.

### How much disappears with the paper?

[VERIFIED] `code/neighbors.py`, `results/knn.csv`: weighted 5-NN, with ties at the fifth neighbor broken by release index. Enantiomer seeds 0 and 1 have 4,208 and 4,190 tests; 95.9% in each have a same-article training unit. Median nearest within/outside similarity .726/.420 and .725/.418. Same-only AUROC .8755/.8655 among eligible queries; other-only .5447/.5469 on all queries. Scaffold seed 0: .816/.532 (88.38% eligible); random: .852/.546 (96.49%). Five article folds: .539 achiral, .557 chiral, median maximum similarity averaged over folds .413. Time: 6,853 train, 11,521 test, .502/.520. [FROM PROJECT RECORDS] Other-only .544/.544 in Appendix E. [HYPOTHESIS] Tie policy or eligible-query handling could explain the small discrepancy; the earlier script is unavailable.

[VERIFIED] `results/series.csv`: 50.20% positive; 93.42% of 19,510 first blocks have one stereoisomer (86.68% of units). Mean purity .839 over 702 released scaffolds with 5 to 40 units, 40.9% unanimous. Sampled within-article similarity .479 over 21,660 pairs vs .118 across 8,000 random interarticle pairs. `results/conditions.csv`: 75 distinct public representative-article pairs share blocks (135 block links); using all released contributing records gives 136 pairs. [FROM PROJECT RECORDS] Appendix E says 703 scaffolds and 128 paper pairs. [VERIFIED] Neither pairing convention gives 128. No shared first block or benchmark paper crosses an article fold in repeat 0.

[VERIFIED] `results/matched.csv`, first test occurrence of 14,240 distinct enantiomer-test units from 2,104 articles: unrestricted .8625 [.8506,.8727], other-only .5432 [.5251,.5601]. Difference .3193 [.3004,.3381]. Removing same-paper neighbors costs 88.1% [83.5%,93.0%] of AUROC above .5, calculated as (unrestricted minus other)/(unrestricted minus .5). The .0432 residual is not a stereochemical fraction: this retriever is achiral. [HYPOTHESIS] No unique percentage decomposes the trained chiral model. The .023 gain over its achiral twin is a different intervention.

[VERIFIED] H1 primary, same minus other. Both nearest similarities must land in the same bin. These are all available cases, not the much larger population where both pools merely contain a neighbor in the bin.

| Tanimoto | n | Same | Other | Gap [95% CI] |
|---|---:|---:|---:|---:|
| <.40 | 369 | .598 | .508 | .091 [-.001,.184] |
| .40 to <.50 | 219 | .694 | .571 | .122 [.007,.240] |
| .50 to <.60 | 286 | .770 | .542 | .227 [.126,.318] |
| .60 to <.70 | 234 | .822 | .614 | .208 [.109,.308] |
| >=.70 | 392 | .917 | .595 | .322 [.200,.443] |

[VERIFIED] WEAK. Only the last bin clears both the count and positive-CI criteria. In the secondary caliper design, choose the closest same-paper analog admitting an other-paper match within .01 in the same bin, then its closest similarity match. Pooled across 10,895 distinct queries, mean similarities .3819/.3807, 1-NN gap .124 [.101,.145]. With both nearest neighbors matching the same nonempty scaffold, the natural-maxima 5-NN gap is .359 [.299,.414] (1,695). Restricting the caliper triples separately by solvent, temperature, concentration, or magnitude leaves gaps .142, .139, .142, .206 (5,478, 5,509, 4,645, 1,942). Magnitude is label-conditioned. [HYPOTHESIS] No one recorded condition explains the association. The caliper changes which neighbors are retrieved. Author, catalyst and route are not controlled, so this is not an effect caused by publication.

[VERIFIED] H9, `code/context.py`, `results/orientation.csv`: chiral similarity prefers the same orientation for 3,449/4,257 within-paper vs 2,564/4,257 outside-paper neighbors when both orientations resolve. Inverting the sign of a mirror-favored neighbor raises outside AUROC .534 to .599 and changes inside .674 to .660. Gap .141 to .062; attenuation .079 [.049,.108], 56.2% [38.5%,72.4%]. KEEP on that subset only. There were 4,177 inside and 5,949 outside ties among 10,895 triples. Including all with ties scored .5 removes just 32.3% [15.3%,47.8%].

### Transfer outside the analog tail

[VERIFIED] H7, `code/strata.py`, `results/support.csv`: pooled repeat 0. Using public train only, the <.40, >=.55 and >=.70 sets have 9,312, 3,064 and 576 units. The last two overlap. Chiral 5-NN scores .529/.661/.735, dm .494/.518/.582, plain 3D .517/.549/.584 on 5,718/1,820/353. Mirror ECFP reaches .562 [.536,.589], .757 [.724,.786] and .822 [.773,.864]. [HYPOTHESIS] The close-analog tail is strong, but not the only source of transferable information.

[VERIFIED] Counting even withheld training structures when finding the nearest neighbor leaves 8,867 queries from 1,447 articles below .40. Mirror ECFP .563 [.536,.591] vs achiral .513 [.484,.539], paired +.051 [.016,.085]; plain chiral .520 [.495,.547]. With a nonempty scaffold absent from train as well, mirror .559 vs achiral .496, +.063 [.025,.103] on 6,911. `code/stability.py`, `results/stability.csv`: among 8,012 units remote in every assignment, mean pooled AUROC .563 vs .516, component-paired gain .047 [.016,.078]. Repeat 4 alone includes zero.

[VERIFIED] `results/within.csv`: the equally weighted mean within 562 mixed-sign remote articles is .527 [.497,.557] for mirror ECFP on 5,908 units. It ranks the positive partner higher with half-credit score .584 [.456,.707] across 160 opposite-sign remote pairs. On all 582 opposite-sign pairs, .616 [.550,.678]. [HYPOTHESIS] The OOF remote advantage does not demonstrate reliable within-series ordering. A Tanimoto threshold does not define wholly new chemistry.

### Magnitude and conditions

[VERIFIED] H2 KILL. `results/restrictions.csv`: mirror ECFP pooled .6220 [.6018,.6413] to .6365 [.6117,.6594] on 9,878 units from 1,714 articles; gain .0145 [-.0057,.0335]. Removing small values alone gives +.0160 [.0100,.0216] on 16,952. Blank ee alone -.0002 on 15,514; solvent alone +.0025 on 16,092. Joint pair-unit AUROC .630 to .673 (1,186 to 570, +.042 [-.021,.113]); first-appearance enantiomer pair-unit .864 to .865 (778 to 379). [HYPOTHESIS] A blank ee field is not evidence of optical purity. A signal in larger rotations does not rescue the benchmark as a whole.

[VERIFIED] `results/subgroups.csv` contains counts and article CIs for all six requested axes, plus weighted monotone fits. Below 5 degrees .557 [.520,.596] (2,110), at 50 to <100 .650 [.617,.683] (4,140). Five to six centers .716 [.672,.756] (1,718), seven or more .642 [.562,.714] (890). The monotone fit pools the latter bins at .691. Chloroform .623 (12,914), methanol .629 (3,178); singletons .614 (613), articles with >=40 units .637 (3,933). [HYPOTHESIS] Treat these as case mix, not effects of manipulating a solvent or a center.

### H5: ligand ordering and mirror symmetry

[VERIFIED] KILL. On 21,076 public units from 2,352 articles, signed molar refractivity (MR) logistic regression scored 0.525 [0.502, 0.548] vs 0.622 [0.602, 0.641] for mirror ECFP, the best full-coverage reference. The paired difference was -0.097 [-0.126, -0.069], below the +0.01 cutoff. MR beat matched CIP (0.484) by 0.042 [0.011, 0.072], but not clearly the unsigned control (0.496; difference 0.030 [-0.001, 0.061]). Plain chiral ECFP scored 0.569. MR 5-NN scored 0.530 plain and 0.536 [0.514, 0.559] antisymmetric vs 0.482 unsigned. On 9,902 single-centre units: MR 0.515 [0.477, 0.550], CIP 0.482, antisymmetric MR 5-NN 0.554, mirror ECFP 0.618; MR minus mirror ECFP -0.103 [-0.154, -0.053] (`results/stereo_absolute.csv`).

[VERIFIED] Split explicit-H Wildman-Crippen MR within three bonds by first ligand on shortest paths, sharing ring ties and giving a virtual fourth ligand zero. Sign count, sorted MR, gaps and local chemistry by descending MR permutation parity (641 tied centres of 50,203 contribute zero) or RDKit CIP R/S. Aggregate by sum and by the centre maximizing the geometric mean of six MR gaps, averaging ties. Fit train-RMS-scaled odd logistic regression without intercept or conditions, plus uniform 5-NN with readout `0.5 + (p(x) - p(mirror))/2` (`results/stereo_coefficients.csv`). No explicit axial tags were present. Recomputing both signed descriptors from canonical mirror SMILES gave maximum oddness residual 5.69e-14 or less. MR logistic and odd kNN probabilities complemented within 2.23e-16; 265 and 2,400 tied at 0.5. Released `p_aug` complemented within 1.12e-16 on 213 measured mirror pairs matched on solvent, temperature (23 if missing) and concentration (`results/stereo_checks.csv`).

### Relative sign: opposite or equal, not which is positive

[VERIFIED] WEAK (`results/stereo_relative.csv`). Among 1,207 same-solvent nonmirror InChIKey first-block pairs in 317 held-out components, 524 had opposite signs. Predicting disagreement scored 0.663 [0.587, 0.738], beating the achiral twin (0.556) by 0.107 [0.039, 0.172]. The gain over the best reference, mirror ECFP disagreement (0.601), was 0.062 [-0.014, 0.149]. The AUROC cleared 0.60 but the paired lower bound did not clear zero. On measured mirrors, 582/593 signs opposed; disagreement AUROC was 0.544 [0.371, 0.718]. Benchmark Pair AUROC instead scores absolute signs on the 1,186 endpoints: mirror ECFP 0.630 [0.548, 0.702].

[VERIFIED] Secondary: for 63,123 same-article, same-solvent, same-nonempty-scaffold pairs of different constitutions (12,352 opposite; 1,170 components), disagreement AUROC reached 0.762 [0.723, 0.798] vs 0.583 achiral and 0.661 mirror ECFP, a gain over mirror ECFP of 0.101 [0.068, 0.136]. [HYPOTHESIS] This suggests transferable series relationships, not absolute sign prediction. Large series contribute quadratically many pairs; differences between series could drive the pooled ranking.

[VERIFIED] Both endpoints stayed in one fold. Each training partition pooled mirrors and nonmirrors with series, weighting all first-block pairs and all series pairs equally in total. Histogram gradient boosting (80 iterations, seven leaves) used block equality, binary Morgan similarity and molecular counts; the stereo version added direct vs mirrored chiral similarity and MR/CIP agreement. Features were unchanged by endpoint exchange or joint reflection. Neither model saw article identity, magnitude or anchors. The comparator uses `p + q - 2pq` from released probabilities, an independence score.

[VERIFIED] `python code/stereo.py` imports `code/stereo_features.py` and reads `data/orexp_benchmark_units.parquet`, `predictions/preds_extra_lgbm.parquet` and article-fold neural predictions under `$OREXP_DATA` (default `cache/release`). Both CSVs pool repeat 0, folds 0 to 4; separate folds 0 to 2 rows include partial references. New fits used public labels only; test rows, not necessarily training sets, were identical. CIs use 2,000 paired article resamples (pairs and endpoints: connected components), conditional on fitted scores. `best_reselected` maximizes over eligible references within each draw. CPU seconds: 72.95 descriptors, 10.37 absolute fits and setup, 5.04 relative fits and features, 19.74 evaluation.

### An oriented ligand model without a preferred substituent ordering

[VERIFIED] `code/alignment.py`: each ligand contributes indicators of its element and local rooted neighborhoods at depths 0, 1 and 2 from the attached atom. Hydrogen contributes one indicator. The representation of a center is the signed exterior product of the four indicators in RDKit neighbor order: expand one indicator from each ligand, discard repeated indices and multiply the permutation parity by the tetrahedral tag. Include the central element. Sum over centers and L2-normalize the sparse vector. Logistic regression uses C=1 and no intercept, solvent, article, temperature, concentration or measured magnitude. The absolute-value control keeps relative configurations that can survive the sum; it is mirror-even, not strictly achiral.

[HYPOTHESIS] This operation matches partial substituent environments while preserving orientation. It does not impose one order by CIP or polarizability, and it is not a calculated optical response. No novelty claim. The failure of a single physical ranking does not rule out transferable local structure.

[VERIFIED] H8 KEEP. `results/alignment.csv`: 786,491 observed coordinates, 449 zero vectors. On 21,076 OOF units the oriented model scores .6652 [.6432,.6846], absolute control .5372 [.5137,.5601], mirror ECFP .6220, difference +.0432 [.0214,.0655]. Single center: .663 vs .618, +.046 [.010,.082], n=9,902. Strict remote: .598 [.569,.626], gain +.035 [-.004,.073], n=8,867. The remote increase over mirror ECFP is inconclusive.

[VERIFIED] `code/validate.py`, `results/validation*.csv`: identical vectors under 500 random atom renumberings, exact negation in 300 synthetic mirrors, complementary scores on all 593 real graph-mirror pairs. The model averages .6616 (SD .0231) across the 25 article folds vs .6180 (.0182) mirror ECFP; paired repeats 1 to 4 gain .0441 [.0217,.0650] after component resampling. Even against a public-only, same-head logistic regression on normalized unfolded chiral Morgan count differences the gain is .0336 [.0131,.0537]. Forward test n=11,521: .6123 vs .5829, +.0295 [-.0075,.0627]. H10 WEAK.

[VERIFIED] Mean fold pair AUROC .680 vs .636 is not a win on direct ordering. In repeat 0, oriented pair AUROC .662 vs .630, +.032 [-.069,.130]. Within 582 opposite-sign pairs the oriented score is .575 [.498,.648] vs .614 [.548,.676] for mirror ECFP (1e-12 tie tolerance; `within.csv` uses exact ties). Nonmirror concordance .664 [.585,.736] on 524 pairs. [HYPOTHESIS] Ranking across pairs rewards confidence in easy families. Correctly orienting both sides of one pair is a different question.

### Three measured anchors: how to use structure

[VERIFIED] `code/context.py`, `results/anchors.csv`, 19,026 units, 1,190 papers, repeat 0, five independent panels per target, other constitutions only. Mean sign AUROC is .723 for majority, .783 for fraction positive, .801 for averaging fraction with target mirror probability, .807 for the achiral weighted vote and .811 for the chiral weighted vote. The last beats fraction by .0275 [.0240,.0316] and majority by .0872 [.0828,.0920]. [HYPOTHESIS] Most of that incremental gain needs similarity, not chirality.

[VERIFIED] Secondary: weight each anchor by exp(5 max(Tdirect,Tmirror)); flip its measured sign if the mirror is closer, abstain at equal similarity. This gives .815 [.802,.827] sign and .804 [.748,.860] pair AUROC on 1,062 eligible pair units vs .538 using fractions. Different queries can have different panels in this experiment.

[VERIFIED] H11 KEEP. `code/panels.py`, `results/panels.csv`: with one shared panel per paper, 468 distinct pairs from 105 articles contributed 6,603 pair-draws across 20 panels. Sign-only and achiral always tied; plain chiral scored .630, unanchored mirror ECFP .648 [.581,.711], aligned vote .724 [.667,.785], paired +.076 [.013,.155]. The latter tied on 1,849 pair-draws, counted as half. [HYPOTHESIS] The actionable distinction is whether to copy or invert the known sign. This is a conditional few-shot experiment, not a solution for the first compound in a new paper.

### Article volume: evidence for a slope, not a forecast

[FROM PROJECT RECORDS] Appendix D: 105 to 2,094 training papers, .547 to .629 for mirror ECFP. [VERIFIED] `code/volume.py`, `results/volume.csv`: a public reimplementation on 12,659 test units over three folds, averaging 94 to 1,883.7 training papers, gives .544 to .614. At 10/20/40/80/100% the proxy gives .544/.552/.552/.605/.614; oriented ligands .590/.604/.625/.663/.664; antisymmetric MR neighbors .528/.540/.555/.532/.545. Slopes per doubling .0217 [.0114,.0317], .0241 [.0160,.0322], .0030 [-.0090,.0149]. These are fixed-draw test-cluster intervals, not uncertainty in the composition of a future corpus.

[HYPOTHESIS] The public proxy broadly agrees on slope but does not reproduce the original endpoints, training labels, fractions or tree settings exactly. Per the log, no extrapolation to .70. Simultaneous changes in corpus size and analog coverage could produce the same slope. A volume-only explanation is especially doubtful given the same-size H8 contrast.

### H3: physical response, before any comparison to test labels

[VERIFIED] `code/h3_gate.py` checked six independent CC BY tier-A sodium-D records against `data/orexp_commercial.parquet` in the pinned release. The six constitutions are distinct and share neither an InChIKey first block nor a benchmark article with the fixed 300. The reference selection targeted small rigid structures and both signs. Three initial candidates with articles in the sample were replaced before any reference responses were computed. `code/h3_references.csv` gives the exact structures, DOI, PMCID, source part and compound labels. The measured values below are the release records, not an independent remeasurement. ORexp compilation CC BY 4.0 per `NOTICE`; no article excerpts redistributed.

| [VERIFIED] Reference (source compound) | Solvent, °C | Measured | Computed | Reflected geometry |
|---|---|---:|---:|---:|
| [(1R,4S)-Fenchone, SI 20b](https://pmc.ncbi.nlm.nih.gov/articles/PMC10028602/) | acetone, 27 | -41.5 | -9.28 | +9.28 |
| [Trifluoromethyl dioxabicyclic enone, SI 21](https://pmc.ncbi.nlm.nih.gov/articles/PMC12581009/) | dichloromethane, 28 | -292 | -318.35 | +318.35 |
| [(1R,6R)-Diazabicyclic lactam, 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7287629/) | dichloromethane, 20 | -238 | -406.08 | +406.08 |
| [(3aS,7aS)-Methylhexahydroindenedione, SI (+)-1f](https://pmc.ncbi.nlm.nih.gov/articles/PMC11969547/) | chloroform, 23 | +44 | -111.61 | +111.61 |
| [(S)-2-Methyl-2-phenyloxirane, 4a](https://pmc.ncbi.nlm.nih.gov/articles/PMC6268480/) | chloroform, 24.3 | +20.4 | +52.79 | -52.79 |
| [Indolizinoindolone, SI (R)-4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6146909/) | chloroform, 20 | +221 | -54.85 | +54.85 |

[VERIFIED] All six runs returned 589.3 nm (printed 2.10 eV), and reflecting x on each optimized geometry negated the reported response exactly to the printed 0.01. Four of six computed signs matched, including both signs. The implementation check required successful responses and mirror checks throughout, plus a strict majority matching experiment including both signs. This operational check was fixed before running the references; the registration required a convention check but specified no agreement threshold. No inversion, fit, reference removal after calculation or experimental magnitude scaling. See `results/h3_gate.json`, `results/h3_references.csv` and `results/h3_reference_conformers.csv`. [HYPOTHESIS] This checks sign handling, not predictive accuracy. Even two of these six fairly rigid controls were wrong.

[VERIFIED] `code/h3_engine.py` used RDKit ETKDGv3 (seed 20261213, ten attempts, 0.25 Å pruning) and a 300-iteration MMFF94 prescreen with UFF or unscreened fallback. Select up to three distinct starts within 8 kcal/mol in prescreen energy order. Optimize each at GFN2-xTB (`--opt normal`) with ALPB where possible. Require convergence, atom sequence, finite results, basic distance checks, and retention of specified tetrahedral and E/Z stereo. Keep distinct minima within 3 kcal/mol, using symmetry-aware 0.45 Å heavy-atom RMSD at both selection stages. Compute electronic response on every retained minimum; missing response invalidates that unit. Use normalized exp(-ΔE/RT) weights with `xtbopt.xyz` energies and reported temperature or 298.15 K. No vibrational, degeneracy or explicit solvent corrections. The response itself is gas phase.

[VERIFIED] `xtb4stda` generated `wfn.xtb`; `stda -xtb -e 14 -p 3 -oprot 1` used the velocity representation with a single-line `wavelength` file containing `589.3`. Parse `alpha(n=1.0)`, the specific rotation in degrees mL g⁻¹ dm⁻¹ without the program's generic refractive correction, not the `Phi` molar field. Check each against `Phi(n=1.0) = alpha(n=1.0) × molecular weight / 100` within 0.5% or 0.04 absolute. See the [manual](https://github.com/Theoretical-Chemistry-Group-UCLouvain/std2/releases/download/v1.6.3/stda_manual.pdf), §§3.1 to 3.2, [velocity response](https://github.com/Theoretical-Chemistry-Group-UCLouvain/std2/blob/v1.6.3/linear_response.f#L4362-L4388) and [mass conversion](https://github.com/Theoretical-Chemistry-Group-UCLouvain/std2/blob/v1.6.3/linear_response.f#L4524-L4552). The 14 eV configuration window, 10⁻³ Eh secondary selection and three starts are finite CPU-budget choices. [HYPOTHESIS] This is not a reproduction of the hybrid-DFT calculations of [de Wergifosse et al.](https://doi.org/10.1063/5.0020543). The xTB orbitals, truncated response, missing conformers, weighting and absent solvent polarization in the response could each affect the sign. Neither failure nor success determines the performance of converged TDDFT.

[VERIFIED] Solvent handling was completed before scoring. The initial map based on `xtb --help` omitted ethanol. The [v6.7.1 source](https://github.com/grimme-lab/xtb/blob/v6.7.1/src/solv/model.f90#L300-L325) and an `xtb ... --gfn 2 --alpb ethanol --sp` test on o-xylene confirmed native ethanol parameters. `cache/sample.csv` has seven such rows, e.g. 22099 (PMC13616893), 19883 (PMC12459656), 1600 (PMC10301092), 4326 (PMC6780263), 19430 (PMC10648734), all `solvent=ethanol`. `code/h3_ethanol.py` retains their initial gas-energy controls separately and uses ALPB for all seven, regardless of response. The one unknown solvent (21696) stays gas; chloroform-d maps to chloroform. No release data were modified.

[VERIFIED] The first five in frozen order took 4.80, 1.53, 4.92, 6.31 and 11.06 worker-seconds, with 12 retained conformers (`results/h3_first_five.csv`). The three-worker batch used 16.205 s wall (`time python code/h3_run.py --limit 5`). After timing, both remaining batches were launched in one sequence for all 300, with an intermediate checkpoint at 150, without viewing test agreement. Timings include embedding, screening, optimization, response and worker overhead but exclude the initial reference panel. `flip` means opposite signs among retained conformers; cancellation is 1 minus the absolute ensemble response divided by the weighted mean absolute response.

[VERIFIED] `python code/h3_qc.py` independently reconstructed the weights, temperatures, solvent assignments and responses from `results/h3_units.csv` and `results/h3_conformers.csv`. All 300 units yielded a response: 294 MMFF94 and 6 UFF prescreens, 299 solvent-weighted and 1 gas, 15 default temperatures. Of 854 optimized starts, 47 were outside the energy window and 25 duplicates, leaving 782 responses and no numerical failures. Retained counts were 1/2/3 for 24/70/206 units. Among 276 multi-conformer units, 163 had opposite-sign contributions. Cancellation reached 50% in 70 units; 28 ensemble signs opposed the lowest minimum. Absolute ensemble response was below 10 in 41 and at least 50 in 138 (`results/h3_qc.json`). Joining `results/h3_ethanol_gas.csv` to the final units on `idx`, two of seven signs changed under ethanol optimization and weighting (22099: +46.12 to -14.30; 7924: -4.73 to +23.25). [HYPOTHESIS] These are sensitivities, not experimental errors or proof of a solvent mechanism.

[VERIFIED] Mean, median and maximum final worker time were 6.13, 5.32 and 27.98 s per unit. Including the separate ethanol step and the initial seven gas controls, the timed sample commands below took 645.325 s cumulative wall and 0.480 CPU-hours (user plus system, `results/h3_timing.json`). Reference validation and downstream analysis are excluded.

[VERIFIED] Toolchain: RDKit 2026.09.3 (BSD-3-Clause), Python 3.12.3, NumPy 2.5.5; pinned binaries and parameters hashed in `results/h3_gate.json`. The source READMEs specify LGPL-3.0-or-later for [xTB 6.7.1](https://github.com/grimme-lab/xtb/tree/v6.7.1), [stda 1.6.3](https://github.com/Theoretical-Chemistry-Group-UCLouvain/std2/tree/v1.6.3) and [xtb4stda 1.0](https://github.com/grimme-lab/xtb4stda/tree/v1.0). The bundled `xtb4stda` executable additionally prints a non-commercial academic-use notice (`x4 -help`). This is an academic calculation; no binaries or upstream source redistributed. Use the upstream terms, not the repository licence, for external programs.

[VERIFIED] Reproduction sequence from the research directory after `code/sample.py`, Linux x86-64. On restart repeat only the interrupted command with the same arguments. Keep the engine, gate and runner byte-identical for checkpoint reuse. The output is final after the solvent pass and QC, not at the 150-row checkpoint.

```bash
export H3_BIN="$PWD/cache/h3-bin" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -s unlimited
bash code/h3_install.sh
python code/h3_gate.py --source "${OREXP_DATA:-cache/release}/data/orexp_commercial.parquet"
time python code/h3_run.py --limit 5
time python code/h3_run.py --limit 150 && time python code/h3_run.py --limit 300
time python code/h3_ethanol.py
python code/h3_qc.py
```

### H3 result: a negative for this response method

[VERIFIED] `code/sample.py`, `results/sampling.csv`, `results/sample.csv`: 11,553/21,076 public units (54.8%) meet the size, rotor, single-component, charge and radical filters. These are graph proxies for closed shells. Folds 0 to 2 have 7,141 eligible among 12,659 scored units. The 300 from 222 papers include 34 per magnitude group below similarity .40 and 33 per group in each other bin. Each magnitude group totals 100. Distances for sampling use public training units. Comparisons use identical test indices.

[VERIFIED] `code/response.py`, `results/response.json` and `results/physics_metrics.csv`. Sign accuracy and AUROC use different predictions: for physics, the sign of the computed rotation and the rotation itself. For the ten released ML comparators use the fixed classification thresholds and the continuous score. These are stratified-sample metrics, not a population-wide accuracy estimate.

| [VERIFIED] Method | Correct / 300 | Accuracy [95% CI] | Sign AUROC [95% CI] |
|---|---:|---:|---:|
| Ensemble response | 158 | .527 [.468,.585] | .545 [.478,.612] |
| Lowest retained minimum | 152 | .507 [.452,.565] | .526 [.462,.593] |
| Achiral ECFP | 158 | .527 [.463,.591] | .527 [.454,.600] |
| Plain chiral ECFP | 189 | .630 [.573,.684] | .665 [.600,.723] |
| Mirror ECFP | 177 | .590 [.527,.650] | .675 [.603,.738] |
| Antisymmetric 3D | 186 | .620 [.555,.678] | .632 [.559,.701] |
| Oriented ligands, supplementary | 188 | .627 [.567,.686] | .696 [.630,.757] |

[VERIFIED] Physics minus best released accuracy -.103 [-.191,-.044], reselecting the maximum in each draw. Against the fixed chiral model the interval is [-.180,-.023]. Signed Spearman .098 [-.023,.223]. Weighting the nine cells back to eligible fold sizes gives .530 accuracy. Lowest-similarity bin: 56/102 (.549) vs .588 plain chiral and .451 mirror ECFP. No clear gain there either. H3 KILL by the registered upper-difference-bound rule; H4 was not fitted. This rule covers the unfavorable case where zero is excluded rather than included.

[VERIFIED] Rigid (0 or 1 rotor) 14/33 [.265,.594], flexible 144/267 [.474,.600]. With disagreeing conformers 78/163 vs 80/137 otherwise; at least half cancelled 31/70 vs 127/230 otherwise. Computed magnitude >=50: 79/138 [.486,.657]; <10: 17/41 [.263,.568]. Ensemble vs minimum +.020 [-.013,.054]. Chloroform 106/189, dichloromethane 26/50, methanol 12/38. These are secondary, not selection thresholds.

[HYPOTHESIS] Cancellation is common, but cannot on these data be assigned as the sole cause. Rigid and non-flipping subsets do not rescue the method. Neither a rotor count nor dominance in a truncated search proves rigidity. Solvent cohorts differ in chemistry. Distinguishing search truncation from electronic error and solvation calls for paired interventions, not a larger unaltered run. The QM9-OR comparison in Appendix D is a different Hamiltonian on a different domain.

## 5. Decisions

[VERIFIED] Decisions below use the rules in section 3. Cost is work performed (no GPU training), not estimated queue time. WEAK includes unresolved thresholds. Results files under section 4 give the paired intervals and counts.

| Test | Decision threshold, abbreviated | Result | Verdict | Cost |
|---|---|---|---|---|
| H1 natural maxima | Two supported gaps >=.08, CI excludes zero to reject | Only 1/2 eligible bins clears both | WEAK | Two similarity matrices, 13 partitions |
| H2 joint restriction | KEEP +.05; KILL <+.02 | +.0145 | KILL | Rescore |
| H3 response | >=.65, lower >=.58, gain >=.08, paired lower >0 | .527, gain -.103, upper -.044 | KILL | 782 retained responses, 0.480 CPU-h sample |
| H4 correction | H3 eligible and not killed | Gate closed | UNTESTED | 0 fits |
| H5 MR | >=.60 and >=+.03 over mirror; KILL <=+.01 | .525, -.097 | KILL | 5 folds per encoding |
| Relative sign | >=.60 and beats both controls by CI | .663, vs mirror CI crosses zero | WEAK | 10 fits |
| Three anchors | >=+.02 over fraction, CI positive, also beats majority | +.0275 | KEEP | 95,130 target-draws |
| H6 volume | Project .70 by 25,000 papers only if reproducible | Original protocol unavailable | WEAK, proxy only | 18 training subsets per method |
| H7 remote | >=.55, above chance and achiral by CI | .563, +.051 | KEEP | Rescore and distance checks |
| H8 oriented | >=+.03 and CI positive | +.0432 | KEEP | 10 fits with control |
| H9 orientation | >=50% attenuation with positive CI in AUROC units | 56.2% of gap on informative subset | KEEP | 10,895 triples |
| H10 stability | Repeats >=+.03 and time lower >0 | +.0441; time lower -.0075 | WEAK | 25 folds and time per map |
| H11 common panel | >=.70, gain lower >0 | .724, +.076 | KEEP | 6,603 pair-draws |

## 6. Data quality (AI audit)

### Record evidence (AI audit)

[VERIFIED] `python code/quality_ai.py` joins v0.3 `data/orexp_{commercial,non_commercial,benchmark_unit_records,benchmark_units}.parquet` by record ID and unit key: 81,542 public records, 22,578 Tier A, 21,076 valued units. [VERIFIED] Only 15,366 Tier A records have visible snippets (CC BY/CC0); `results/quality.json` and `audit/quality_*.csv` contain counts and review evidence, not excerpts or edits.

#### Concentration and magnitude

[VERIFIED] `quality_concentration.csv`: 811 records below 0.01 and 28 above 20 g/100 mL after converting mg/mL (Tier A: 105 and 0); another 27 report `%` without a basis in the unit field (1 A). [VERIFIED] Examples (c, rotation): PMC8782007 OR02552f2a4e6e 0.001, -47.3; PMC6025042 OR06bdd7a34294 0.007, +8.6 (explicit g/100 mL); PMC6274521 OR1d28eee58356 28.45, +15; PMC10383453 OR2eb50b4de6f2 30, +0.36; PMC8582070 ORe255f6e6b9bc 1%, +60.5.

[VERIFIED] Of 80,404 assumed-unit records, 57,145 had matching c in the first rotation parenthesis; no alternative unit was detected there. [FROM PROJECT RECORDS] The roughly 300 pending changelog entries include methods-level conventions. [HYPOTHESIS] Neither extreme c nor a missing inline unit establishes a conversion; adjudication needs the changelog and paper methods.

[VERIFIED] PMC3915196 has 25 mg/mL records (22 A), all without wavelength and none mapped, even by InChIKey: OR02253eae6927 23.8 (+7.5), OR5c322223a607 21.8 (-5.9), OR13386644e0a3 8.3 (+7.7). [VERIFIED] The proposed tenfold benchmark exposure from this article is absent; normalized concentration medians match all 21,058 units with complete, convertible public inputs.

[VERIFIED] Excluding any unit touched by the 866 candidates (87 units, 41 benchmark articles) changes pooled article repeat-0 mirror ECFP log10(1+|α|) MAE from 0.3735835 to 0.3735819, Δ -0.0000016 (paired 95% article bootstrap -0.000278 to +0.000254). [VERIFIED] Numeric tails alone (86 units) give Δ +0.0000053; separately dropping all 135 mg/mL units gives +0.0004434. [VERIFIED] `results/quality_mae.csv` uses fixed `predictions/preds_extra_lgbm.parquet` (`q_aug`), with plain, achiral and pooled enantiomer-appearance controls (`preds_fp_all.parquet`); exclusions measure evaluation sensitivity, not refitting.

#### Literature clauses, ee and repeated records

[VERIFIED] `quality_literature.csv`: 403 visible Tier A snippets contain `lit.`, 389 within 60 characters of the focal rotation mark. [VERIFIED] A separate screen requiring an earlier rotation finds 14 inline `lit` modifiers, 6 preceding `lit` references and 4 weaker numeric citations: 24 unflagged records in 5 articles contributing to 20 units, 11 as sole measurements. [VERIFIED] Earlier vs flagged rotations: PMC10813182 OR85fddec7bd55 +5.0 vs +4.5; PMC12898138 OR5224fc6ed681 -66.17 vs -68.1; PMC13276025 OR86ff4cf61310 +22.3 vs +3.6. [HYPOTHESIS] These may be literature comparisons counted as measurements. [VERIFIED] PMC7155093 OR6e89c637a9a2 +23.2 shares a unit (+23.5) with OR848c60d2be73 +23.8; neither snippet is available.

[VERIFIED] `quality_ee.csv`: 3,185 of 5,882 Tier A records with `ee_context` have snippets; 40 show distinct percentages on opposite sides of `lit` with a second rotation. [VERIFIED] AI audit of ten (first ID per article, first ten IDs): eight match the sample, including PMC6017622 OR0010c993232c +18.6 (91%, comparator 99%). [VERIFIED] Six of all 40 match the comparator, retained in six units; none crosses 95% at record level. [VERIFIED] Stored vs sample: PMC9966292 OR2a10d8c169e7 -0.4 (94 vs 10%), ORd9b67aa625d6 +5.1 (94 vs 6%); PMC7179117 ORaa1e586139d3 -51.3 (97 vs 96%), ORb528fafc6cae +16.5 (98 vs 99%). [HYPOTHESIS] The fix is incomplete; this targeted screen cannot estimate prevalence.

[VERIFIED] `quality_duplicates.csv`: five Tier A pairs share PMCID, full InChIKey and rotation. [VERIFIED] Three carry duplicate flags (PMC12610577 OR61c087752118 -10.6; PMC11894651 OR1961c50e293e -46.5; PMC12124433 OR98783cdf1a9a -49.8), one a literature flag (PMC8895408 OR4c4055e046e1 -16); unflagged PMC11207095 ORa01d444ff3a7 and ORf12b0c0f9de9 both give -10.59 but c differs (1.13 vs 1.96).

#### Name and structure

[FROM PROJECT RECORDS] Older name-sign agreement: 1,077/1,113. [VERIFIED] `quality_sign.csv`: strict initial parenthesized signs agree in 185/185 nonzero public Tier A names; allowing signs anywhere gives 258/262. [VERIFIED] PMC10558451 has negative name signs on OR200bbccafc10 +65.2, OR43caac9d78ed +16.0 and OR80acc6558871 +49.1; PMC4578372 OR70786afb9ca0 has a positive name sign but -497, explicitly attributed to the R isomer after +502 and +504. [VERIFIED] Three of 221 signed labels disagree (two units): PMC10946832 OR2bbd7c20a36e and PMC10100050 OR456d2a88255b (+ label, -17.6); PMC7418559 ORcd73a9f27332 (- label, +153).

[VERIFIED] `quality_stereo.csv`: the name requires more R or S centres than RDKit `rdCIPLabeler` finds in 2/19,290 Tier A records (2/18,085 units), none of 10,325 single-descriptor/single-centre records. [VERIFIED] Name vs graph multisets: PMC9490816 OR5b88bcef796d +162 RSS vs SSS; PMC11986676 ORb76e6b605a33 +68.67 SS vs SR. [VERIFIED] Another 502 conflict only under legacy RDKit, e.g. PMC9811495 OR010bf4f97630 -93 (S vs legacy R), PMC11998939 OR011a64e21a0c +22.2 (R vs S), PMC12815920 OR043c595ef22f -1.59 (S vs R). [VERIFIED] D/L local orientation, independent of optical sign, agrees in 926/926 uniquely matched cases (699 hexopyranoses, 44 pentofuranoses, 183 amino-acid derivatives; 1,758 token hits). [HYPOTHESIS] Multisets can miss locant swaps; priority assignment and graph conventions can mimic stereochemical conflicts.

### Conditions and replicate evidence (AI audit)

[VERIFIED] `code/checks.py`, `results/conditions.csv`: of 22,578 tier-A records, 21,918 are 589 nm, 107 have another known wavelength, 553 lack wavelength. [FROM PROJECT RECORDS] The 660 outside the sodium-D filter are not all dispersion measurements. [VERIFIED] Non-D examples: OR00793a1ba2ea, PMC11165589, +51.1 at 436; OR0103337ff5dd, PMC8162448, -106.7 at 436; OR0191c7443449, PMC10411629, -12.6 at 365. Wavelength absent: OR0010543d6532, PMC13468047, -28.78; OR0026d7cd1b95, PMC11168086, -137.58; OR002fa0617fe4, PMC10884080, +21. Only one structure-solvent key spans D and another reported wavelength.

[VERIFIED] Median group MAD 4.15 degrees, two sign conflicts among 205 replicate groups; one among 26 with |median| <10. All four endpoints: ORbc15d924a76a PMC9456008 -36.5 vs OR1a92027646a1 PMC12215956 +130.13; ORe6c280597530 PMC9313880 -0.55 vs ORf464c2017aed PMC7756304 +5.10 (`audit/replicate_opposition.csv`). Two of 62 multisolvated structures disagree. All 15 chloroform/methanol signs agree, Pearson .490 and median absolute difference 25.3 degrees. Chloroform, g/100 mL, 13,301: Spearman(c, absolute rotation) -.030. [HYPOTHESIS] Replicates are selected, not an unbiased estimate of the label-noise rate.

### Same-sign measured mirrors (AI audit)

[VERIFIED] Inverting tetrahedral tags in the 21,076 valued v0.3 units gave 593 same-solvent mirror pairs: 582 opposite signs and 11 same (7 within 6 articles, 4 across articles). `python code/audit_pairs.py --check-sources` matched value, sign presence and concentration on all 24 contributing PDF entries (16 main, 8 SI) and checked PMC OA article licences (10 CC BY, 4 CC BY-NC, 1 CC BY-NC-ND). `audit/same_sign_pairs.csv` gives all decisions; `audit/same_sign_pair_evidence.csv` links records, articles, licences, files and one-based pages. Attribution and figure readings are AI annotations, not outputs of the numeric check.

[VERIFIED] Three record links affect two pairs. PMC6813633 p13: OR6b1faae67f2e (+4.6) belongs to 3a, not 36; ORa7ee53cb8fef (+2.8) to a 77:23 precursor mixture, not 34. PMC8464940 p5: OR57833ee7bf76 (-4.7, c 0.85) belongs to 2-epi-3a. The actual 3a entry (+23.6, c 0.2) opposes ORbac6e495bbf4 (-21.2, PMC7180638 p14).

[VERIFIED] One further pair is diastereomeric: PMC12464761 SI pp7-8, OR1eff58e5beda (-275.4) and ORc8616b380f28 (-6.2), retain the same R BINOL axis absent from the encoded stereo. Another has conflicting identity: ORbececee003c6 (+54.9, PMC11339977 SI p23) is named (2S,3R) but drawn (2R,3S), like OR35efb1cf15b7 (+88.5, PMC8157646 SI p25).

[VERIFIED] Seven remain unresolved, including three with secondary SI drawing discrepancies. RDKit assigned configurations differing from the encoded ones for four of six selected wedge transcriptions: the +54.9 entry above and PMC12198953 SI Figs S47/S49/S50 (OR8cfbcf10a817 unsigned 88.2, OR951b99c97bb8 -35.7, ORa5e8ec2818d3 -35.9). The tetralol R unit +46.815 aggregates +130.13 (OR1a92027646a1, PMC12215956 SI p24) and -36.5 (ORbc15d924a76a, PMC9456008 p8). No pair established duplicate polarimetry or a solvent/concentration-driven sign reversal. No changes applied.

### Highest-confidence failures (AI audit)

[VERIFIED] `code/cases.py`, `audit/confident.csv`, `results/case_{counts,tokens}.csv`: rank the largest absolute differences between binary target and OOF score. Use the strongest full-coverage released model, the strongest explicitly antisymmetric neural model (three folds), and additionally H8. Each contributes 50 errors; 128 distinct units. One representative record per unit, closest to the median; all source record IDs retained. Categories overlap.

| [VERIFIED] AI audit | Papers | Remote <.4 | Magnitude <10 | Multiple centers | Separated/net charge | Any formal charge | Compatible signed token / visible |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mirror ECFP | 18 | 0 | 26 | 22 | 1 | 5 | 48/48 |
| Antisymmetric 3D | 23 | 19 | 8 | 38 | 0 | 10 | 27/27 |
| Oriented ligands | 14 | 1 | 21 | 9 | 0 | 0 | 33/33 |

[VERIFIED] Examples, measured value and positive score: PMC13454313 OR5d366819128c -11.5/.921; PMC6995531 ORd8d2c64c7e12 +23.1/.083; PMC6839562 OR0c72de7cdc5a +48/.007; PMC3079179 ORa7e6ffbce134 -55/.972; PMC10685343 OR81ded9c7a544 -17.2/.932. PMC9814375 alone accounts for 19 of 50 errors in each of mirror ECFP and H8. None had an observed cross-solvent reversal, explicit axial/planar cue or mismatch in the release's formula, name-sign or CIP fields. No additional label allegation is made from confidence.

[HYPOTHESIS] Multiple centers do not establish opposing physical contributions. Unencoded axes, unseen solvent changes and assignment errors cannot be ruled out by token matching. These screens are not estimates of prevalence, source stereochemistry or assay validity.

## 7. Proposed manuscript changes

[HYPOTHESIS] Defensible claim: most of the achiral retrieval advantage is contingent on access to the paper. Local stereochemical orientation nevertheless improves zero-shot sign ranking on held-out articles. Absolute ranking, direct within-pair ordering and sign inference with a known panel are distinct tasks. Keep the full benchmark intact and identify the public analysis explicitly.

### Replacement pairs

[FROM PROJECT RECORDS] Left sides below are short anchors only. [HYPOTHESIS] The full right sides are proposed text, not applied. [VERIFIED] Support for the new numbers: `matched.csv`, `support.csv`, `validation_folds.csv`, `physics_metrics.csv`, `panels.csv`. [FROM PROJECT RECORDS] The unchanged full-set baseline range and symmetry results are from Appendix D. Do not combine public and full-population rows into a single ranking.

Abstract, last three sentences, in order:

1. “The models also change” → On the public subset, excluding same-article neighbors removed 88% of the achiral nearest-neighbor AUROC above chance.
2. “Training with mirror images” → Mirror training improved the ranking of measured enantiomers, and the mirror-trained fingerprint retained a sign AUROC of 0.563 among 8,867 units with no training neighbor at a Tanimoto similarity of 0.40 or higher.
3. “On held-out articles, the mirror-trained fingerprint model still ranks” → A linear classifier encoding the orientation of groups around each stereocenter reached a mean sign AUROC of 0.662 across 25 public article folds, without a clear improvement in ordering the two members of an enantiomer pair.

[VERIFIED] Abstract: 87 to 85, net -2 whitespace-delimited words. [HYPOTHESIS] Retain the preceding standard-baseline sentence only with its existing fingerprint, neighbor, graph and 3D scope. The new linear baseline is a separate public analysis.

Conclusions, two open-problem sentences, in order:

1. “Predicting the sign for compounds from articles” → Local stereochemical orientation improved sign ranking across articles in the public benchmark, but the advantage was uncertain on the time split and did not establish better ordering within measured enantiomer pairs.
2. “A sign that is computed” → On a stratified sample of 300 molecules with at most 30 heavy atoms and six rotatable bonds, approximate ensemble rotations at 589.3 nm predicted 158 signs correctly, compared with 189 for chiral fingerprints on the same molecules; whether more accurate calculations can improve transfer remains open.

[VERIFIED] Conclusions: 84 to 77, net -7 whitespace-delimited words. [HYPOTHESIS] No change to the final evaluation recommendation. Preserve the acknowledgement exactly: “This work was supported by the NSERC CREATE for Accelerated Discovery (AccelD), grant number 596133-2025.”

### Benchmark and SI

[HYPOTHESIS] Replace the existing ten-neighbor discussion with this sentence: “On the same 14,240 public test units, excluding neighbors from the test article reduced achiral 5-NN sign AUROC from 0.863 to 0.543, removing 88.1% (95% CI 83.5 to 93.0%) of the excess above chance.” Table layout: rows unrestricted, same only, other only, caliper matched, oriented matched; columns eligible units, papers, median or mean similarity (name which), AUROC, paired difference and CI. Group rows by common query set. Do not divide the achiral contrast by the trained chiral model's AUROC.

[HYPOTHESIS] New SI, separately:

- Population crosswalk and random-split denominator sensitivity (`record_comparison.csv`, `random_partner.csv`); replace the claim about benchmark exposure from PMC3915196 with the mapping check.
- H1 common support, H2 restrictions and H7 stability; include the mixed-paper macro result. Replace a duplicate main-text baseline description with one short ligand-model paragraph and one transfer panel. Put model derivation, H5, size controls and forward validation in SI. No method-priority claim.
- Pair AUROC, probability of opposite signs and within-pair concordance in separate columns. Include H11 as a separate three-measurement use case. Include same-sign AI audit decisions and literature/ee candidates, not new release labels.
- One negative physics table with exact sample design, sign controls and failures. Do not present xTB as equivalent to the earlier calculated set. Defer expanded response and hybrid studies.

### Acceptance risks, in order

1. [HYPOTHESIS] Independent chemical validation. Not done. The targeted AI audit identified assignments worth resolving, and cannot establish corpus accuracy independently. Seek blinded source review on an untouched article sample.
2. [HYPOTHESIS] Mixing cohorts or dependent folds. Computed public crosswalk, component sensitivity and direct paired intervals. Not computed: original private-label reanalysis. Replace fold-as-independent significance claims with cluster uncertainty; fitted-model uncertainty still remains.
3. [HYPOTHESIS] Overclaiming stereochemical learning. Computed achiral/even twins, remote, matched-head, time, direct-pair and common-panel checks. A new lab-disjoint test is missing.
4. [HYPOTHESIS] Chemistry of reported conditions and assignments. Computed measured repeats and threshold screens, not systematic review of method sections, electronic convergence or all axial elements.
5. [HYPOTHESIS] Fairness to neural models. Rescored available predictions on matching folds. The budget, representation and training-set access differ; do not claim an architecture ceiling.

### Reference checks and placement

[VERIFIED] `python code/references.py`, `results/references.csv`: 13 Crossref metadata matches, six DOI redirects and one fetched conference PDF. A redirect alone is not content verification. Crossref lists Zhu and King-Smith under 2027; the publisher HTML request returned 403, so the earlier first-online date and numerical claims remain [FROM PROJECT RECORDS]. The proceedings PDF contains Shi, ChiDeK, ACMP, 589.3 and CAM-B3LYP. No DOI is assigned here to that conference paper.

Proposed one-sentence placements [HYPOTHESIS], subject to checking the cited passages:

- Introduction, [Zhu and King-Smith](https://doi.org/10.1039/d6dd00766j): “Recent configuration prediction work motivates distinguishing ordinary cross-validation from transfer to new articles.”
- Introduction, [Mamede et al.](https://doi.org/10.1021/acs.jcim.0c00876): “Earlier work on single-center compounds motivates reporting performance by structural support.”
- Computed datasets, [Zhou et al.](https://doi.org/10.1021/acs.jcim.4c02374): “Computational classification on QM9 tests a different target from experimental solution rotation.”
- Representation controls, [Orsi and Reymond](https://doi.org/10.1186/s13321-024-00849-6): “A fingerprint designed to retrieve similar stereoisomers need not distinguish the signs of their rotations.”
- Chirality models, [Shi et al.](https://proceedings.iclr.cc/paper_files/paper/2026/file/13b2f88be223cd2b4d6be67b56e02fa8-Paper-Conference.pdf): “ChiDeK uses determinant kernels for chirality, including a computed axial-rotation task distinct from this experimental benchmark.”
- Response discussion, [de Wergifosse et al.](https://doi.org/10.1063/5.0020543): “Conformer-resolved calculations motivate averaging a signed response rather than selecting one minimum.”
- Limitations, [D'Cunha and Crawford](https://doi.org/10.1021/acs.jpca.1c00803): “Solvent-dependent population weights do not account for the solvent's effect on electronic response.”

## 8. Figures

[VERIFIED] `python code/figures.py` renders seven-inch PDFs and 300 dpi PNGs from the tables below. Captions are proposed text [HYPOTHESIS].

1. [Transfer](figures/transfer.pdf) ([PNG](figures/transfer.png)). “(a) Same-article and other-article nearest neighbors matched within 0.01 Tanimoto on identical queries. (b) Sign ranking in held-out articles against similarity to public training units; points are at bin medians. Intervals resample articles.” [VERIFIED] `matched.csv` (secondary caliper, queries may enter multiple bins), `support.csv`, `curve.csv`.
2. [Ranking](figures/ranking.pdf) ([PNG](figures/ranking.png)). “(a) Oriented ligand AUROC minus each baseline by assignment. (b) Direct enantiomer concordance with three common anchors per paper; mirror ECFP uses none. Intervals resample connected components.” [VERIFIED] `validation.csv`, `panels.csv`.
3. [Cases](figures/cases.pdf) ([PNG](figures/cases.png)). “Confident errors of (a) mirror ECFP, (b) antisymmetric 3D and (c) oriented ligands. Labels give measured rotation and predicted positive score.” [VERIFIED] RDKit MolDraw2DCairo, first two eligible distinct papers per model after CC BY and <=30-heavy-atom filters, no repeated paper across columns. `audit/confident.csv`, `results/gallery_sources.csv`. AI audit examples, not representative prevalence.
4. [HYPOTHESIS] SI proposal: aligned 1 × 2 physics figure. In a, plot sign accuracy with paired intervals for the ensemble, lowest minimum and fixed chiral ECFP at each similarity band from `physics_metrics.csv`. In b, order `h3_units.csv` by cancellation, show retained conformer responses from `h3_conformers.csv` as open black dots scaled by weight and the ensemble as a petrol tick. Caption: “(a) Matched sign accuracy by training support. (b) Conformer-specific and weighted rotations for the same molecules.”

## 9. Open questions

1. [HYPOTHESIS] Does the signal survive new laboratories? [VERIFIED] H8 gains .0432 on article OOF, but the time CI crosses zero. [HYPOTHESIS] Freeze the code, collect new laboratory-disjoint articles and measure direct as well as pooled endpoints. Cost: author disambiguation and new source review, cheap scoring.
2. [HYPOTHESIS] What ceiling does cancellation impose? [VERIFIED] 163 ensembles span both signs, 70 cancel by at least half. [HYPOTHESIS] Measure sign stability to independently converged conformer populations and replicate polarimetry; a calculation's disagreement is not a noise ceiling. Cost: conformer search and paired experiments.
3. [HYPOTHESIS] Can dispersion identify the sign mechanism? [VERIFIED] One D/other wavelength key and 62 multisolvated structures. [HYPOTHESIS] Collect deliberately matched wavelength and solvent series before fitting response curves. Cost: targeted spectroscopy or source extraction.
4. [HYPOTHESIS] Should relative sign be primary? [VERIFIED] Nonmirror disagreement .663, while a direct mirror ordering gain is uncertain. [HYPOTHESIS] For assignment prefer direct within-pair concordance; keep absolute ranking for unpaired molecules. Obtain more opposite-sign diastereomers. Cost: few fits, high data curation.
5. [HYPOTHESIS] Does ECD help? [FROM PROJECT RECORDS] The small ECD reserve was untouched. [HYPOTHESIS] Test whether signed band positions and intensities improve prediction over structure alone in independently matched compounds. Preserve the reserve. Cost: metadata linkage before any training.
6. [HYPOTHESIS] Is a physics-in-the-loop release worth more than another model? [VERIFIED] The current response loses on accuracy and rank. [HYPOTHESIS] Require a cross-method panel with convergence flags and evidence of incremental signal before large-scale computation. Cost: the two CPU controls below, then higher-level response if warranted.
7. [HYPOTHESIS] Could publication-specific absolute configuration explain what H9 leaves? [VERIFIED] The informative caliper gap remains .062. [HYPOTHESIS] Encode catalyst hand, starting material and biosynthetic family from open methods in a blinded matched subset. Cost: source annotation, then simple conditional tests.
8. [HYPOTHESIS] Which anchor panel is most informative? [VERIFIED] 1,849/6,603 H11 decisions tied. [HYPOTHESIS] Compare prospective coverage-maximizing selection with random panels while hiding every target value. Cost: local pair similarities, plus three assays per new series.
9. [HYPOTHESIS] Does labelling a center suffice for axial systems? [VERIFIED] A same-sign pair retained an unencoded axis. [HYPOTHESIS] Resolve axial configurations in a source-stratified sample and rebuild the graph-mirror test there. Cost: drawing review and stereochemical encoding.
10. [HYPOTHESIS] Is more data useful without more analogs? [VERIFIED] H6 proxy slope .0217 per doubling. [HYPOTHESIS] Hold each test molecule's nearest-neighbor support fixed while expanding training articles. Cost: multiple blocked learning curves with repeated training draws.

## 10. Nibi job specifications

### CPU physics controls on Nibi

[HYPOTHESIS] Both comparisons cost zero GPU-hours. Prioritize by information per CPU-hour. Inputs for each: the same locked `cache/sample.csv` from `code/sample.py`, the six `code/h3_references.csv` controls, and the tools from `code/h3_install.sh`. Do not use new samples, mix modes or retune after seeing the comparisons. Use pilot outputs as the control. A matched environment on both arms matters: if RDKit, Python, NumPy or executable hashes differ from `results/h3_gate.json`, use the optional `pilot` control array with the same Nibi environment. Recheck the reference panel independently for each configuration before test calculations.

1. [HYPOTHESIS] `search`: does additional conformational sampling rescue sign transfer? Increase ETKDGv3 candidates from 10 to 32 and distinct GFN2 starts from 3 to 12; keep electronic response and all pruning thresholds fixed. Compare ensemble sign accuracy on matched units, with secondary strata by rotor count and cancellation. KEEP if gained accuracy is at least 0.05 with a paired 95% lower bound above zero. KILL if the upper bound is below 0.05; otherwise inconclusive. Budget 12 tasks with 23 to 27 units each, roughly 10 to 20 min per task or 2 to 4 core-hours at about four times the pilot cost per unit. Allow 0.10 GiB persistent results/logs plus 1 GiB temporary storage per task on node-local disk.
2. [HYPOTHESIS] `response`: is the electronic configuration space too narrow? Retain the original sampling, increase the energy window from 14 to 20 eV and tighten perturbative inclusion from 10⁻³ to 10⁻⁴ Eh. This tests response truncation, not a change of Hamiltonian. Same paired KEEP/KILL as `search`; report the sign-change fraction even without a gain. Budget 36 tasks with 7 to 9 units each, roughly 15 to 60 min per task, 9 to 36 core-hours assuming 40 to 150 s per retained response plus calibration. This is a planning range, not a measured Nibi speed. Reserve 0.10 GiB persistent results/logs and 1 GiB node-local temporary disk per task. Inspect the explicit per-conformer 600 s response timeout count.

[HYPOTHESIS] Optional `pilot` control for matched environments only: 3 tasks with 94 to 108 units, about 10 to 20 min per task or 0.5 to 1 core-hour. Reserve 0.05 GiB persistent results/logs and 1 GiB node-local temporary disk per task. Require the same sign checks as on the VM; if they fail, stop that mode. No independent hypothesis or extra ML fitting for the control. For each comparison require at least 150 common successes and report asymmetric failures, else no inference. Pair bootstrap by article on identical indices, 2,000 draws, using the H3 scoring protocol. These are method diagnostics, not replacements for the H3 decision.

[VERIFIED] `python code/h3_array_test.py` exercised the array logic offline with uncomputed sentinel rows: exact dispatch and assembly, single-row restart, completed-task no-op, rejected stale configuration, reversed indices, missing or extra result. `bash -n code/h3.sbatch` passed. No Nibi jobs submitted. `code/h3_array.py` names checkpoints and results with method, mode, split, repeat, seed, fold, shard count, shard and task. Each completed molecule is checkpointed atomically. A task lock excludes concurrent writers; a configuration hash covers code, hyperparameters, versions, data and tool hashes. Collection requires exactly 3, 12 or 36 distinct tagged results, validates their full stored configurations, and verifies one-to-one ordered manifest coverage, including explicit failures.

[VERIFIED] After the pilot, both proposed settings passed the reference-only preflight on this VM (`python code/h3_gate.py --mode "$MODE" --out "cache/checks/$MODE"` for `search` and `response`; `results/h3_array_preflight.csv` stacks the two reference tables with their mode). Both agreed on 4/6 experimental signs. Widening the response window and tightening selection together changed two control signs relative to pilot, one toward experiment and one away (4a and (R)-4). Neither proposed setting was tested on sample units.

[HYPOTHESIS] Stage `code/` and the byte-identical locked manifest in a scratch run directory. Use a persistent scratch venv with the module stack below; no package installation in jobs. Budget an additional 0.5 GiB shared for binaries, venv and inputs. If outbound downloads are not available, prepare `H3_BIN` on a networked Linux x86-64 machine and stage it privately under the upstream terms. From the staged research directory:

```bash
module load StdEnv/2023 python/3.12 rdkit
export ROOT=/scratch/ilkham/orexp_physics/h3_v1
export H3_BIN=/scratch/ilkham/orexp_physics/deps
mkdir -p "$ROOT/logs" /scratch/ilkham/venvs
python -m venv --system-site-packages /scratch/ilkham/venvs/orexp_h3
source /scratch/ilkham/venvs/orexp_h3/bin/activate
python -c 'import numpy, rdkit; print(numpy.__version__,rdkit.__version__)'
bash code/h3_install.sh
python code/h3_array_test.py
sbatch --job-name=orexp-h3-search   --array=0-11 code/h3.sbatch search
sbatch --job-name=orexp-h3-response --array=0-35 code/h3.sbatch response
# Only if the environment requires a matched control:
sbatch --job-name=orexp-h3-pilot    --array=0-2  code/h3.sbatch pilot
```

[VERIFIED] Full `code/h3.sbatch`, shared across separately submitted arrays:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=orexp-h3
#SBATCH --account=def-ravh011_cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/ilkham/orexp_physics/h3_v1/logs/%x_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load StdEnv/2023 python/3.12 rdkit
source /scratch/ilkham/venvs/orexp_h3/bin/activate
export H3_BIN=/scratch/ilkham/orexp_physics/deps
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_STACKSIZE=500M TMPDIR="${SLURM_TMPDIR:?}" PYTHONDONTWRITEBYTECODE=1
ulimit -s unlimited
python code/h3_array.py --root /scratch/ilkham/orexp_physics/h3_v1 \
    --mode "${1:?pilot, search or response}" --task "${SLURM_ARRAY_TASK_ID:?}"
```

[HYPOTHESIS] After each independent array completes, use that same shell setup and substitute its mode below. On requeue, a task resumes its last complete molecule boundary. For a timeout without automatic requeue, submit the same complete array; already-complete tasks validate and exit. Do not reuse a run directory after changing the environment or settings.

```bash
MODE=search
python code/h3_array.py --root "$ROOT" --mode "$MODE" --collect
python code/h3_qc.py --out "$ROOT/$MODE"
```

[VERIFIED] Each mode writes `references/<tag>/`, `checkpoints/<tag>.json`, `results/<tag>.json` and aggregate `h3_units.csv`, `h3_conformers.csv`, `h3_qc.json` below `$ROOT/$MODE`. `pilot`, `search` and `response` on Nibi all apply the ethanol mapping directly. No second solvent pass is required on Nibi.

[VERIFIED] Local paired analysis after collection and QC: bring each mode's aggregate CSVs back under separate directories. From the research directory run `python code/control.py results <search-folder>` and `python code/control.py results <response-folder>`; replace `results` by the matched pilot folder if required. `code/control.py` asserts exact sample order, reports common and asymmetric availability, and returns paired accuracy gains and sign-change intervals overall and by rigidity. `python code/response.py --folder <mode-folder>` recomputes the complete contrast table for that arm. [HYPOTHESIS] Since the original H3 failed, treat any positive sensitivity as exploratory. No scale-up to all tier A is justified by this pilot.

## 11. Proposed project notes

### PROJECT_STATUS, 2026-12-13 ET

- [VERIFIED] Public v0.3, 21,076 valued units. `research/2026-12-13/`: banning same-paper neighbors removes 88.1% of achiral 5-NN excess AUROC. Mirror ECFP .563 on 8,867 remote units vs achiral .513. Oriented ligand linear model .662 vs mirror .618 across 25 article folds; forward advantage unresolved. Three shared anchors with orientation: .724 vs .648 within-pair, 468 pairs. `REPORT.md` sections 4 to 6.
- [VERIFIED] 300/300 sTD-DFT-xTB responses, 158 right vs 189 chiral ECFP; hybrid gate closed. Same-sign mirror AI audit: 11 pairs, 2 attribution, 1 axis, 1 conflicting drawing/name, 7 unresolved. No data, paper or website edits. Nibi specs only.

### DEAD_ENDS, 2026-12-13 ET

- [VERIFIED] Do not scale this three-start, 14 eV response protocol unchanged. Rigid subset 14/33. Do not use a larger measured rotation, missing ee and common solvents as a general cure (+.0145). Radius-three scalar MR ranking .525 vs .622 mirror ECFP. Timing and methods in `results/h3_timing.json`, `results/stereo_absolute.csv` and `results/restrictions.csv`.
- [HYPOTHESIS] Keep ligand alignment separate from scalar ranking. Do not equate pooled pair AUROC with identifying which member is positive, or infer laboratory-disjoint transfer from article-disjoint scores.

[VERIFIED] Untested: H4 (H3 KILL), H6's original-data forecast (withheld labels and training protocol unavailable), source-controlled author/route mechanisms and the Nibi sensitivity proposals (no cluster access).
