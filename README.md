# De novo protein binders targeting EGFR domain III

Design and computational characterisation of 20 de novo miniprotein binders
targeting the extracellular domain III of the human epidermal growth factor
receptor (EGFR) — the epitope recognised by cetuximab.

**Status:** preprint in preparation. This repository holds the sequences,
run settings, analysis code and derived data behind that manuscript.
Nothing here has been tested experimentally.

---

## What was done

Binders were generated with [BindCraft](https://github.com/martinpacesa/BindCraft),
which couples AlphaFold2-Multimer hallucination with in-loop ProteinMPNN
(soluble weights) sequence redesign and PyRosetta interface scoring.
Twenty designs across 8 structurally independent backbones passed the
acceptance filters. They were then characterised for:

- **Epitope specificity** — residue-level conservation of the contacted
  surface across the ErbB family (EGFR / HER2 / HER3 / HER4)
- **Overlap with the cetuximab epitope**
- **N-glycan occlusion** — whether the targeted surface is reachable on the
  glycosylated receptor
- **Steric compatibility with the intact receptor** — clash against the
  full extracellular region rather than the isolated domain
- **Orthogonal structure prediction** — re-prediction with Boltz-2, which is
  trained independently of AlphaFold2

## Contents

```
sequences/accepted_designs.fasta    20 accepted designs, grouped by backbone
settings/                            exact BindCraft configuration used
  egfr_d3.json                       target definition and hotspots
  default_4stage_multimer_hardtarget.json
  default_filters.json               acceptance thresholds
  run_settings_as_used.json          the above plus campaign-level overrides
analysis/                            sequence-level analysis
  seqs.py                            sequences and backbone assignment
  analyse.py                         biophysical properties, pairwise identity
  outputs.py                         supplementary table and composition figure
  colab_cells/                       specificity, glycan and clash analyses
data/                                derived results (see data/README.md)
structures/                          design models (see structures/README.md)
```

## Reproducing the analyses

The sequence-level analyses need only Biopython:

```bash
pip install biopython matplotlib
cd analysis && python outputs.py
```

The structural analyses in `analysis/colab_cells/` were run in Google Colab
against the design PDBs and a reference receptor structure; they expect the
paths given at the top of each file.

Binder generation itself requires a GPU and the BindCraft environment; it is
not reproducible from this repository alone.

## Important caveats

**The campaign ran in two phases.** Designs 1–11 were produced with
`max_mpnn_sequences = 2`; designs 12–20 with `max_mpnn_sequences = 6`,
after the limit was raised mid-campaign. Sampling depth is therefore not
uniform across the set. `run_settings_as_used.json` records the final value;
the two-phase history is noted in its `_provenance` field.

**Cysteine was forbidden.** `omit_AAs: "C"` was set, so the absence of
cysteine in all 20 designs is a constraint, not an observation.

**Composition is method-biased.** Glutamate and lysine are strongly enriched
relative to Swiss-Prot. This is the known signature of ProteinMPNN helical
design and should not be read as a property of the target.

**No experimental validation.** Every number here is computational. AlphaFold2
and Boltz-2 agreement is evidence of self-consistency, not of binding.

## Data and code availability

All derived data in `data/` and all code in `analysis/` are released under the
licences below. The BindCraft settings in `settings/` are the stock
distribution files with the campaign-level overrides noted above.

## Licence

- Code (`analysis/`): MIT, see `LICENSE`
- Data, sequences and settings: CC BY 4.0, see `LICENSE-DATA`

## Citation

> Aissous, Z., Ha, K., Tran, E. De novo protein binders targeting EGFR domain III.
> Manuscript in preparation for bioRvix

## Disclosure

AI assistance in this project, regarding the code used in Google Colab

## Contact

Zakaria Aissous — aissouszakaria@gmail.com
