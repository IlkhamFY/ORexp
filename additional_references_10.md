# Ten additional references for ORexp

Checked against the live Crossref works API on 18 December 2026, with the LNCS volume taken from the publisher front matter and one abstract taken from Europe PMC where Crossref stores none. None of these ten DOIs or titles is among the 33 entries already in the manuscript bibliography.

The set is balanced as 3 + 2 + 2 + 3:

- three papers on optical rotation theory, solvent, and conformational sensitivity
- two papers on chirality-aware graph models
- two papers on extraction of experimental chemistry from the literature
- three papers on benchmark design and chiroptical learning (time split, activity cliffs, ECD)

Pattanaik and co-workers' tetrahedral message-passing networks were left out: the version in hand is the preprint arXiv:2012.00094, and a Crossref query on the author and the title returned no journal or proceedings record. Zhu and King-Smith, *Digital Discovery*, DOI 10.1039/d6dd00766j, is a peer-reviewed optical-rotation sign model (Qingyi Zhu and Emma King-Smith; received 22 September 2026, accepted 3 December 2026, first published 7 December 2026). Crossref currently records the year as 2027 and leaves volume, issue, and page empty, so the paper stays out of the paste-ready block until those fields are assigned. Srebro-Hooper and Autschbach, *Annu. Rev. Phys. Chem.* **2017**, *68*, 399–420 (DOI 10.1146/annurev-physchem-052516-044827) was verified in full and is the survey to add if the introduction needs one review on top of the three primary studies below.

## 1. Overview

| Key | Authors | Year | Venue | Topic | Verified DOI |
|---|---|---:|---|---|---|
| `srebro2011or45` | Srebro, M.; Govind, N.; de Jong, W. A.; Autschbach, J. | 2011 | *J. Phys. Chem. A* | TD-DFT optical rotation benchmark | [10.1021/jp2055409](https://doi.org/10.1021/jp2055409) |
| `mennucci2002pcm` | Mennucci, B.; Tomasi, J.; Cammi, R.; Cheeseman, J. R.; Frisch, M. J.; Devlin, F. J.; Gabriel, S.; Stephens, P. J. | 2002 | *J. Phys. Chem. A* | Solvent effects on [α]D | [10.1021/jp020124t](https://doi.org/10.1021/jp020124t) |
| `caricato2015conf` | Caricato, M. | 2015 | *J. Phys. Chem. A* | Conformational sensitivity of specific rotation | [10.1021/acs.jpca.5b05103](https://doi.org/10.1021/acs.jpca.5b05103) |
| `gainski2023chienn` | Gaiński, P.; Koziarski, M.; Tabor, J.; Śmieja, M. | 2023 | *Lect. Notes Comput. Sci.* (ECML PKDD) | Chirality-aware message passing | [10.1007/978-3-031-43418-1_3](https://doi.org/10.1007/978-3-031-43418-1_3) |
| `yan2025chignn` | Yan, J.; Wang, H.; Yang, W.; Ma, X.; Sun, Y.; Hu, W. | 2025 | *J. Chem. Inf. Model.* | Stereosensitive graph model | [10.1021/acs.jcim.4c02259](https://doi.org/10.1021/acs.jcim.4c02259) |
| `swain2016cde` | Swain, M. C.; Cole, J. M. | 2016 | *J. Chem. Inf. Model.* | Chemical information extraction | [10.1021/acs.jcim.6b00207](https://doi.org/10.1021/acs.jcim.6b00207) |
| `wang2025nmrextractor` | Wang, Q.; Zhang, W.; Chen, M.; Li, X.; Xiong, Z.; Xiong, J.; Fu, Z.; Zheng, M. | 2025 | *Chem. Sci.* | LLM extraction of experimental spectra | [10.1039/d4sc08802f](https://doi.org/10.1039/d4sc08802f) |
| `sheridan2013timesplit` | Sheridan, R. P. | 2013 | *J. Chem. Inf. Model.* | Time-split validation | [10.1021/ci400084k](https://doi.org/10.1021/ci400084k) |
| `vantilborg2022cliffs` | van Tilborg, D.; Alenicheva, A.; Grisoni, F. | 2022 | *J. Chem. Inf. Model.* | Activity cliffs and generalization | [10.1021/acs.jcim.2c01073](https://doi.org/10.1021/acs.jcim.2c01073) |
| `li2025ecdformer` | Li, H.; Long, D.; Yuan, L.; Wang, Y.; Tian, Y.; Wang, X.; Mo, F. | 2025 | *Nat. Comput. Sci.* | Chiroptical (ECD) learning | [10.1038/s43588-024-00757-7](https://doi.org/10.1038/s43588-024-00757-7) |

Given names below are the Crossref `given` and `family` fields. For Mennucci et al. those fields are initials, and they are left as initials.

## 2. Entries

### 1. `srebro2011or45`

**Why it belongs in ORexp.** The gas-phase coupled-cluster case, the computed QM9 optical-rotation set, and the semiempirical geometries already cited leave the liquid-phase TD-DFT benchmark for this entry. On 42 organic molecules and three metal complexes, OR45 reports median relative deviations of 25 to 29% between TD-DFT and liquid-phase experiment. Across that set, the range-separated functionals perform, on average, no better than B3LYP and PBE0.

**Where to cite it.** Introduction, and again in the Discussion wherever a computed or learned baseline is placed next to measured [α]. Integration: OR45 is the comparison that fixes the size of the discrepancy still expected when a single calculated specific rotation is read against a solution measurement.

**Verification.** `GET https://api.crossref.org/works/10.1021/jp2055409` returned HTTP 200 on 18 December 2026. `title`: "Optical Rotation Calculated with Time-Dependent Density Functional Theory: The OR45 Benchmark". `author`: Monika Srebro; Niranjan Govind; Wibe A. de Jong; Jochen Autschbach. `container-title`: The Journal of Physical Chemistry A (`short-container-title`: J. Phys. Chem. A). `volume` 115, `issue` 40, `page` 10930-10949. `issued.date-parts`: 2011-09-21; `published-print`: 2011-10-13. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/jp2055409. Live URL: https://doi.org/10.1021/jp2055409. The 25 to 29% figure and the liquid-phase comparison are in the abstract on the ACS article page for that DOI.

### 2. `mennucci2002pcm`

**Why it belongs in ORexp.** Each benchmark unit is one structure in one solvent, and the released record keeps solvent, temperature, concentration, and wavelength. This paper is the DFT/PCM study, with Stephens and Devlin, of sodium D line specific rotations for seven rigid molecules in seven solvents. The calculated solvent trend matches experiment in cyclohexane, acetone, methanol, and acetonitrile, and the measured trend is inconsistent with the Lorentz factor [α]D(solvent) = [α]D(gas)(nD² + 2)/3. The match is poorer in chloroform, benzene, and carbon tetrachloride, where the authors attribute the remainder to nonelectrostatic contributions. Chloroform is one of the ten solvents given an explicit condition feature in the benchmark code.

**Where to cite it.** Introduction, and Methods where the unit key and the solvent features are defined. Integration: the solvent field is retained because, for these rigid solutes, the measured solvent trend in [α]D lies outside the Lorentz refractive-index factor.

**Verification.** `GET https://api.crossref.org/works/10.1021/jp020124t` returned HTTP 200. `title`: "Polarizable Continuum Model (PCM) Calculations of Solvent Effects on Optical Rotations of Chiral Molecules". `author` (initials as stored): B. Mennucci; J. Tomasi; R. Cammi; J. R. Cheeseman; M. J. Frisch; F. J. Devlin; S. Gabriel; P. J. Stephens. `container-title`: The Journal of Physical Chemistry A (`short-container-title`: J. Phys. Chem. A). `volume` 106, `issue` 25, `page` 6102-6113. `issued`: 2002-05-30; `published-print`: 2002-06-01. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/jp020124t. Live URL: https://doi.org/10.1021/jp020124t. The solvent list and the Lorentz-factor statement are in the abstract served with that DOI.

### 3. `caricato2015conf`

**Why it belongs in ORexp.** The release includes ETKDGv3/MMFF and UMA conformers, and the measured specific rotation is a solution observable. Caricato compares stable conformers of (S)-(+)-2-carene and (R)-3-methylcyclopentanone and finds that they differ in both the sign and the magnitude of the specific rotation. A limited number of occupied-virtual configurations accounts for that difference. One generated geometry can therefore disagree with the solution value for a physical reason that sits outside the learning method.

**Where to cite it.** Discussion of the geometry files, and in the Introduction when 3D models of [α] are motivated. Integration: conformers of one constitution can carry opposite specific rotations, which is the physical content of shipping an ensemble of coordinates next to a single reported [α].

**Verification.** `GET https://api.crossref.org/works/10.1021/acs.jpca.5b05103` returned HTTP 200. `title`: "Conformational Effects on Specific Rotation: A Theoretical Study Based on the S̃<sub>k</sub> Method" (Crossref marks S̃<sub>k</sub> with italic and subscript tags). `author`: Marco Caricato (single author). `container-title`: The Journal of Physical Chemistry A (`short-container-title`: J. Phys. Chem. A). `volume` 119, `issue` 30, `page` 8303-8310. `issued`: 2015-07-21; `published-print`: 2015-07-30. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/acs.jpca.5b05103. Live URL: https://doi.org/10.1021/acs.jpca.5b05103. Crossref stores no abstract. The Europe PMC core record for the same DOI (title, author "Caricato M.", pages 8303-8310, year 2015) states the two molecules and the difference in sign and magnitude between conformers.

### 4. `gainski2023chienn`

**Why it belongs in ORexp.** ChIRo and ChiDeK are already cited. ChiENN is the peer-reviewed message-passing layer that makes neighbor order part of the aggregation, so a graph network can give a structure and its mirror image different vectors. That is the representation property the mirror-image test and the enantiomer-pair AUROC are written to expose. The published version is the ECML PKDD 2023 proceedings chapter, which is the version to cite.

**Where to cite it.** Introduction, in the paragraph on chirality-aware models, and Benchmark/Results where the mirror-image fraction is defined. Integration: an order-sensitive aggregation of the ChiENN type is one concrete way for a graph model to respond under the mirror-image test.

**Verification.** `GET https://api.crossref.org/works/10.1007/978-3-031-43418-1_3` returned HTTP 200. `type`: book-chapter. `title`: "ChiENN: Embracing Molecular Chirality with Graph Neural Networks" (a non-breaking space is stored before "Graph"). `author`: Piotr Gaiński; Michał Koziarski; Jacek Tabor; Marek Śmieja. `container-title`: Lecture Notes in Computer Science; Machine Learning and Knowledge Discovery in Databases: Research Track. `page` 36-52. `issued` and `published-print`: 2023. `publisher`: Springer Nature Switzerland. `DOI`: 10.1007/978-3-031-43418-1_3. The chapter record leaves `volume` empty. The parent book `GET https://api.crossref.org/works/10.1007/978-3-031-43418-1` returned HTTP 200, `subtitle` "European Conference, ECML PKDD 2023, Turin, Italy, September 18–22, 2023, Proceedings, Part III", print ISSN 0302-9743, and editors Danai Koutra, Claudia Plant, Manuel Gomez Rodriguez, Elena Baralis, and Francesco Bonchi. The publisher front matter of that book (same DOI) prints "Lecture Notes in Artificial Intelligence 14171" as a subseries of Lecture Notes in Computer Science, with the same print ISSN. Live URL: https://doi.org/10.1007/978-3-031-43418-1_3.

### 5. `yan2025chignn`

**Why it belongs in ORexp.** ChiGNN is a 2025 *JCIM* graph model that embeds tetrahedral chirality, through a Trinity graph and a stereosensitive aggregation, and is trained on enantiomer-sensitive chromatographic retention. It is the in-journal example of a stereosensitive experimental endpoint, beside the optical-rotation models already cited.

**Where to cite it.** Introduction and Benchmark/Results. Integration: the sign AUROC and the enantiomer-pair AUROC ask, for specific rotation, the separation of stereoisomers that ChiGNN is built to learn for retention time.

**Verification.** `GET https://api.crossref.org/works/10.1021/acs.jcim.4c02259` returned HTTP 200. `title`: "ChiGNN: Interpretable Algorithm Framework of Molecular Chiral Knowledge-Embedding and Stereosensitive Property Prediction". `author`: Jiaxin Yan; Haiyuan Wang; Wensheng Yang; Xiaonan Ma; Yajing Sun; Wenping Hu. `container-title`: Journal of Chemical Information and Modeling (`short-container-title`: J. Chem. Inf. Model.). `volume` 65, `issue` 7, `page` 3239-3247. `issued`: 2025-03-21; `published-print`: 2025-04-14. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/acs.jcim.4c02259. Live URL: https://doi.org/10.1021/acs.jcim.4c02259.

### 6. `swain2016cde`

**Why it belongs in ORexp.** The extraction citations already in the list are literature indices, OPSIN, PubChem, a reaction vision-language model, and the infrared sister set. ChemDataExtractor is the *JCIM* toolkit that defined joint extraction of a chemical entity, its properties, and its spectroscopic attributes from paragraphs, captions, and tables, including document-level resolution of identifiers defined elsewhere in the article. That is the record ORexp builds for a specific rotation: value, conditions, and the compound they belong to.

**Where to cite it.** Methods, where attribution, table-like records, and condition fields are described. Integration: reading a number with the compound and the measurement attributes that accompany it, in prose and in tables, is the extraction task ChemDataExtractor formulated for the chemical literature.

**Verification.** `GET https://api.crossref.org/works/10.1021/acs.jcim.6b00207` returned HTTP 200. `title`: "ChemDataExtractor: A Toolkit for Automated Extraction of Chemical Information from the Scientific Literature". `author`: Matthew C. Swain; Jacqueline M. Cole. `container-title`: Journal of Chemical Information and Modeling (`short-container-title`: J. Chem. Inf. Model.). `volume` 56, `issue` 10, `page` 1894-1904. `issued`: 2016-10-06; `published-print`: 2016-10-24. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/acs.jcim.6b00207. Live URL: https://doi.org/10.1021/acs.jcim.6b00207. The same pages and DOI are on the ACS issue contents for volume 56, issue 10.

### 7. `wang2025nmrextractor`

**Why it belongs in ORexp.** NMRExtractor is an independent spectroscopic counterpart of the extraction design: a fine-tuned language model reads open-access articles, keeps experimental NMR conditions with the shifts, and resolves IUPAC names to structures with ChemDraw and, for names that conversion misses, with OPSIN. NMRBank is the resulting open experimental set, with source identifiers. IRexp, already cited, is the infrared set from this group; NMRExtractor is a third-party NMR set built the same way.

**Where to cite it.** Methods, and Discussion when the extraction design is compared with other open experimental sets. Integration: NMRExtractor shows the same sequence on another laboratory observable, open-access text to a named value with its conditions and a structure.

**Verification.** `GET https://api.crossref.org/works/10.1039/d4sc08802f` returned HTTP 200. `title`: "NMRExtractor: leveraging large language models to construct an experimental NMR database from open-source scientific publications". `author`: Qinggong Wang; Wei Zhang; Mingan Chen; Xutong Li; Zhaoping Xiong; Jiacheng Xiong; Zunyun Fu; Mingyue Zheng. `container-title`: Chemical Science (`short-container-title`: Chem. Sci.). `volume` 16, `issue` 25, `page` 11548-11558. `issued`: 2025. `publisher`: Royal Society of Chemistry (RSC). `DOI`: 10.1039/d4sc08802f. Live URL: https://doi.org/10.1039/d4sc08802f. The RSC article page for that DOI gives Chem. Sci. 2025, 16, 11548–11558, first published 28 May 2025, and marks Qinggong Wang and Wei Zhang as equal contributors. Author order matches Crossref.

### 8. `sheridan2013timesplit`

**Why it belongs in ORexp.** The benchmark already reports a random split and a time split (test units first published in 2022 or later; 2021 and unknown years excluded from training). Sheridan is the *JCIM* study that compared those designs with prospective prediction and recommended that a time split be reported together with a random split. Ash and co-workers, already cited, cover method comparison. Sheridan is the citation for the time split itself.

**Where to cite it.** Methods, where `time_role` is defined, and Benchmark/Results, where the time-split metrics are reported. Integration: the 2022 holdout is the prospective-style split Sheridan argued should sit beside random cross-validation, whose estimates he found optimistic relative to later compounds.

**Verification.** `GET https://api.crossref.org/works/10.1021/ci400084k` returned HTTP 200. `title`: "Time-Split Cross-Validation as a Method for Estimating the Goodness of Prospective Prediction." (Crossref keeps a terminal period). `author`: Robert P. Sheridan. `container-title`: Journal of Chemical Information and Modeling (`short-container-title`: J. Chem. Inf. Model.). `volume` 53, `issue` 4, `page` 783-790. `issued`: 2013-04-05; `published-print`: 2013-04-22. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/ci400084k. Live URL: https://doi.org/10.1021/ci400084k. The recommendation to report a time split together with a random split is in the abstract at that DOI. The bib entry below omits that terminal period so the rendered reference ends with one stop.

### 9. `vantilborg2022cliffs`

**Why it belongs in ORexp.** Sign AUROC on a random or scaffold split can stay high when few test cases are close analogs with the opposite label. van Tilborg, Alenicheva, and Grisoni define activity cliffs as structurally close pairs with a large potency difference, benchmark 24 models on 30 targets, and find that ordinary accuracy hides the failure on those pairs. Enantiomer pairs and opposite-sign diastereomer pairs in one solvent are the specific-rotation form of that test, which is why the evaluator reports enantiomer-pair AUROC, diastereomer concordance, and the mirror-image fraction.

**Where to cite it.** Benchmark/Results, next to those three scores. Integration: MoleculeACE is the precedent for scoring the pairs a global metric averages away, and the stereoisomer scores are that precedent applied to [α].

**Verification.** `GET https://api.crossref.org/works/10.1021/acs.jcim.2c01073` returned HTTP 200. `title`: "Exposing the Limitations of Molecular Machine Learning with Activity Cliffs". `author`: Derek van Tilborg; Alisa Alenicheva; Francesca Grisoni. `container-title`: Journal of Chemical Information and Modeling (`short-container-title`: J. Chem. Inf. Model.). `volume` 62, `issue` 23, `page` 5938-5951. `issued`: 2022-12-01; `published-print`: 2022-12-12. `publisher`: American Chemical Society (ACS). `DOI`: 10.1021/acs.jcim.2c01073. Live URL: https://doi.org/10.1021/acs.jcim.2c01073. The Europe PMC abstract for the same DOI confirms the activity-cliff definition, the 24 methods, the 30 targets, and the MoleculeACE benchmark.

### 10. `li2025ecdformer`

**Why it belongs in ORexp.** The optical-rotation learning papers already cited leave electronic circular dichroism for a separate citation. ECDFormer (*Nat. Comput. Sci.* 2025) predicts ECD peak number, position, and sign and renders a spectrum, using a geometric graph encoder. The article text at the DOI states that the CMCDS labels are TD-DFT spectra (B3LYP/6-31G optimization, CAM-B3LYP/6-31G(d) ECD in Gaussian 16), that the conformational search was omitted, and that the reported split is a random 90/5/5 division. It is the chiroptical learning citation, and it marks the solvent, conformer, and time questions that a measured [α] benchmark still has to ask.

**Where to cite it.** Introduction, with the other learning papers, and Discussion, when the ORexp splits are contrasted with a random split on calculated spectra. Integration: ECDFormer is the published ECD spectrum model to cite beside the optical-rotation classifiers, with the label source and the split stated as calculated and random.

**Verification.** `GET https://api.crossref.org/works/10.1038/s43588-024-00757-7` returned HTTP 200. `title`: "Decoupled peak property learning for efficient and interpretable electronic circular dichroism spectrum prediction". `author`, in order: Hao Li; Da Long; Li Yuan; Yu Wang; Yonghong Tian; Xinchang Wang; Fanyang Mo. `container-title`: Nature Computational Science (`short-container-title`: Nat Comput Sci). `volume` 5, `issue` 3, `page` 234-244. `issued`: 2025-01-03. `publisher`: Springer Science and Business Media LLC. `DOI`: 10.1038/s43588-024-00757-7. Live URL: https://doi.org/10.1038/s43588-024-00757-7. The Nature contents line is *Nat. Comput. Sci.* 5, 234–244 (2025). The Nature author list marks Hao Li and Da Long as equal contributors; Crossref has seven authors and no further names. The calculation protocol and the 90/5/5 split are in the article text retrieved from the DOI. The Crossref record itself stops at the bibliographic fields.

## 3. `references.bib` block

UTF-8. Journal abbreviations follow the Crossref `short-container-title`, with periods supplied for *Nat. Comput. Sci.* Titles are braced and keep the capitalization stored by Crossref. The ChiENN volume is 14171, as printed on the proceedings title page; Crossref leaves that field empty on the chapter.

```bibtex
@article{srebro2011or45,
  author  = {Srebro, Monika and Govind, Niranjan and {de Jong}, Wibe A. and Autschbach, Jochen},
  title   = {Optical Rotation Calculated with Time-Dependent Density Functional Theory: The {OR45} Benchmark},
  journal = {J. Phys. Chem. A},
  year    = {2011},
  volume  = {115},
  number  = {40},
  pages   = {10930--10949},
  doi     = {10.1021/jp2055409}
}

@article{mennucci2002pcm,
  author  = {Mennucci, B. and Tomasi, J. and Cammi, R. and Cheeseman, J. R. and Frisch, M. J. and Devlin, F. J. and Gabriel, S. and Stephens, P. J.},
  title   = {Polarizable Continuum Model ({PCM}) Calculations of Solvent Effects on Optical Rotations of Chiral Molecules},
  journal = {J. Phys. Chem. A},
  year    = {2002},
  volume  = {106},
  number  = {25},
  pages   = {6102--6113},
  doi     = {10.1021/jp020124t}
}

@article{caricato2015conf,
  author  = {Caricato, Marco},
  title   = {Conformational Effects on Specific Rotation: A Theoretical Study Based on the {$\tilde{S}_k$} Method},
  journal = {J. Phys. Chem. A},
  year    = {2015},
  volume  = {119},
  number  = {30},
  pages   = {8303--8310},
  doi     = {10.1021/acs.jpca.5b05103}
}

@inproceedings{gainski2023chienn,
  author    = {Gaiński, Piotr and Koziarski, Michał and Tabor, Jacek and Śmieja, Marek},
  title     = {{ChiENN}: Embracing Molecular Chirality with Graph Neural Networks},
  booktitle = {Machine Learning and Knowledge Discovery in Databases: Research Track},
  series    = {Lect. Notes Comput. Sci.},
  volume    = {14171},
  pages     = {36--52},
  year      = {2023},
  publisher = {Springer Nature Switzerland},
  address   = {Cham},
  doi       = {10.1007/978-3-031-43418-1_3},
  editor    = {Koutra, Danai and Plant, Claudia and {Gomez Rodriguez}, Manuel and Baralis, Elena and Bonchi, Francesco},
  note      = {European Conference, ECML PKDD 2023, Turin, Italy, September 18--22, 2023, Proceedings, Part III}
}

@article{yan2025chignn,
  author  = {Yan, Jiaxin and Wang, Haiyuan and Yang, Wensheng and Ma, Xiaonan and Sun, Yajing and Hu, Wenping},
  title   = {{ChiGNN}: Interpretable Algorithm Framework of Molecular Chiral Knowledge-Embedding and Stereosensitive Property Prediction},
  journal = {J. Chem. Inf. Model.},
  year    = {2025},
  volume  = {65},
  number  = {7},
  pages   = {3239--3247},
  doi     = {10.1021/acs.jcim.4c02259}
}

@article{swain2016cde,
  author  = {Swain, Matthew C. and Cole, Jacqueline M.},
  title   = {{ChemDataExtractor}: A Toolkit for Automated Extraction of Chemical Information from the Scientific Literature},
  journal = {J. Chem. Inf. Model.},
  year    = {2016},
  volume  = {56},
  number  = {10},
  pages   = {1894--1904},
  doi     = {10.1021/acs.jcim.6b00207}
}

@article{wang2025nmrextractor,
  author  = {Wang, Qinggong and Zhang, Wei and Chen, Mingan and Li, Xutong and Xiong, Zhaoping and Xiong, Jiacheng and Fu, Zunyun and Zheng, Mingyue},
  title   = {{NMRExtractor}: leveraging large language models to construct an experimental {NMR} database from open-source scientific publications},
  journal = {Chem. Sci.},
  year    = {2025},
  volume  = {16},
  number  = {25},
  pages   = {11548--11558},
  doi     = {10.1039/d4sc08802f}
}

@article{sheridan2013timesplit,
  author  = {Sheridan, Robert P.},
  title   = {Time-Split Cross-Validation as a Method for Estimating the Goodness of Prospective Prediction},
  journal = {J. Chem. Inf. Model.},
  year    = {2013},
  volume  = {53},
  number  = {4},
  pages   = {783--790},
  doi     = {10.1021/ci400084k}
}

@article{vantilborg2022cliffs,
  author  = {{van Tilborg}, Derek and Alenicheva, Alisa and Grisoni, Francesca},
  title   = {Exposing the Limitations of Molecular Machine Learning with Activity Cliffs},
  journal = {J. Chem. Inf. Model.},
  year    = {2022},
  volume  = {62},
  number  = {23},
  pages   = {5938--5951},
  doi     = {10.1021/acs.jcim.2c01073}
}

@article{li2025ecdformer,
  author  = {Li, Hao and Long, Da and Yuan, Li and Wang, Yu and Tian, Yonghong and Wang, Xinchang and Mo, Fanyang},
  title   = {Decoupled peak property learning for efficient and interpretable electronic circular dichroism spectrum prediction},
  journal = {Nat. Comput. Sci.},
  year    = {2025},
  volume  = {5},
  number  = {3},
  pages   = {234--244},
  doi     = {10.1038/s43588-024-00757-7}
}
```
