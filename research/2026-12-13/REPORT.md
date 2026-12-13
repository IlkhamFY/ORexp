# ORexp: what leaves with the article?

## 1. Executive summary

Pending the tests below.

## 2. Environment and provenance

[FROM PROJECT RECORDS] Target: ORexp v0.3, public valued units only. No release edits or reconstructions. AI audit only.

## 3. Pre-registration log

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

## 5. Decisions

## 6. Data quality (AI audit)

## 7. Proposed manuscript changes

## 8. Figures

## 9. Open questions

## 10. Nibi job specifications

## 11. Proposed project notes

All hypotheses untested at registration.
