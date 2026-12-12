# Fields

One row per reported specific rotation. Both files share these columns.

| Field | Content |
|---|---|
| `record_id` | stable identifier |
| `pmcid`, `doi` | source article |
| `source_part` | `main` (article text) or `si` (supporting information) |
| `licence`, `licence_class` | source licence string and class (`commercial` for CC BY/CC0) |
| `nd_source_licence` | true when the source licence forbids derivatives (ND) |
| `value_deg` | specific rotation as reported, in degrees |
| `sign_explicit` | whether a + or − sign was written |
| `temperature_C`, `wavelength_nm` | measurement temperature and wavelength (589 for the sodium D line) |
| `concentration`, `concentration_unit` | concentration as reported; g/100 mL unless another unit is written |
| `solvent_raw`, `solvent` | solvent as written and canonical name |
| `compound_name`, `compound_label` | compound as named and labelled in the source |
| `attribution` | rule that linked the value to the compound |
| `smiles`, `inchikey`, `structure_source` | resolved structure (OPSIN or PubChem) |
| `n_stereocentres`, `n_unassigned_stereocentres` | stereocentre counts from RDKit |
| `hrms_formula_check`, `cip_check`, `name_sign_check` | formula, stereodescriptor and name-sign checks |
| `racemic_or_relative_name`, `structure_flag` | racemic or relative-configuration name; structure warnings |
| `literature_value` | value quoted from earlier work for comparison, not measured by the authors |
| `table_like`, `ee_context` | value read from a table row; enantiomeric-excess text near the value |
| `tier`, `flag` | quality tier and record flags (`opposite_signs_same_structure`, `duplicate_of:<record_id>`, `unmarked_literature_value`; several are joined by `;`) |
| `snippet`, `snippet_verbatim` | source text around the value; present only for CC BY and CC0 articles |
| `snippet_char_start`, `snippet_char_end` | character offsets of the excerpt in the normalized article text |

## Tiers

- **A**: experimental value, structure with every stereocentre assigned, no formula or stereodescriptor mismatch, no
  racemic or relative-configuration name. PubChem structures enter tier A only when the HRMS formula matches.
- **B**: experimental value attributed to a named or labelled compound.
- **C**: experimental value without an attributed compound.
- **X**: literature value quoted for comparison.
