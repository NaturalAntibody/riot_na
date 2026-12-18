# Per-domain C alignment: plan and status

Living plan. Update it as work proceeds.

## Goal

Prefiltering + SSW detect and align **each C domain individually** (CH1, CH2, CH3, CH4, CL, ...),
not one whole gene as today. Output is **segments for V and for every C domain**, so Fc fusions,
full heavy chains and synthetic mixes (CrossMab, VL-CH1 swaps, ...) are covered.

Today: `align_jc_aa` aligns the remainder after J once, so `AlignmentsAA.c` holds one hit
(effectively the first domain). Only 10 C genes have a numbering mapping.

## Decisions (user, 2026-12-11)

1. Identical genes: one target with a `names` tuple; output joined with `,` (never `|`).
2. Alleles: all, deduplicated by ungapped sequence within species + label.
3. Targets: domain-sized IMGT records only (CH1-CH4, CL, plus merged `H-CH2`, `CH3-CHS`, `CH4-CHS` as published).
   Short records (H, CHS, M, M1, M2) are in the TODO list below.
4. Segmentation: implement BOTH (iterative extract-and-mask, and the segment prefilter) and keep the better.
5. `c_call` = genes common to all domains found; `c_domains` carries per-domain detail.
6. Records stay exactly as IMGT publishes them (no splicing or splitting transforms).
7. Compare with the current baseline (`ngs_baseline`, `multidomain_baseline`, `tests/test_c_numbering.py`),
   but the baseline is NOT an oracle: it only ever aligns the first C domain.

## Steps

1. [x] Domain DB (`notebooks/data_processing/imgt_c_domains.py` -> `imgt_db/<species>/c_domains.tsv`; aa only; nt later): build from `riot_na/databases/imgt_db` -> deduplicated targets with `names`, ids `species|locus|<first name>:<label>`.
2. [x] `GeneAA.names` field (default empty); check hashability for `cachetools.cached`.
3. [x] (prototype `riot_na/alignment/c_domain_aligner.py`, `c_domain_aa` params = copy of `c_aa`) Domain aligner A: iterative prefilter -> SSW -> best passing hit -> mask -> repeat on left/right remainders.
4. [~] (prototype `CDomainSegmentAligner`; clips 1-2 residues at ends) Domain aligner B: reuse `MultiSpeciesSegmentPrefiltering` / `SegmentGeneAlignerAA`; check `min_segment_length`/`min_coverage` on ~100 aa domains.
5. [~] (params added, thresholds copied from c_aa; recalibration in TODO) `c_domain_aa` entry in `AlignerParams`; recalibrate thresholds (`python -m scripts.thresholds`).
6. [x] Result model: keep `AlignmentsAA.c`; add `c_domains` (label, names, query span, alignment). AIRR columns for the domain list (design to confirm).
7. [x] (SSW reference-domain numbering and profile HMM numbering done, see implementation.md §12) IMGT C numbering per domain from the target's own gapped record (M = residue, D = gap column). EU/Kabat stay on existing mapping path.
8. [x] (see implementation.md §7; A preferred) Compare A vs B vs current on: therapeutics (Fc fusions, CrossMab, VL-CH1), full heavy/light chains, baseline sets. Pick the winner.
9. [ ] NT flow using `imgt_db/*/nt`.
10. [~] (tests and README done; speed check and packaging open) Tests, speed check (current ~3.5 ms/AA sequence), packaging (`riot_na/databases` ships in the wheel).

## Decisions, round 2 (user, 2026-12-18)

- Thresholds: leave as is for now (copied from `c_aa`); recalibration is in the TODO.
- Result model = what the per-domain output looks like. Proposal implemented: `MultidomainRiotNumberingAA` returns a list of
  `SegmentedAirrRearrangementEntryAA`; in C-domain mode V domains and every C domain are entries of that list
  (new fields `domain_type` "V"/"C" and `c_domain` label); C entries carry `c_call` (names joined with `,`) and the
  `c_*` alignment fields, V entries carry no C fields; segments partition the query.
- Numbering must work for both engines (SSW and HMM), implemented per domain.
- API and CLI switch: choose `iterative` or `segment` C domain aligner (multidomain mode); README updated.
- Nucleotide flow: TODO.
- Tests on therapeutics: set 1 all therapeutics, set 2 non-standard architectures only (CrossMab, VL-CH1, Fc fusions, ...).

## TODO (deferred)

- Glocal / HMM alignment of C domains to the scheme so divergent ends (IGHE CH2, IGHD CH3, ...) are numbered completely.

- HMM (profile engine) numbering of C domains: profile HMM per C domain built from IMGT-numbered domains, so divergent isotypes (IGHM, IGHA, IGHE, mouse, alpaca) are numbered completely.

- Recalibrate `c_domain_aa` / `segment_c_domain_aa` thresholds (`python -m scripts.thresholds`) for the domain database.
- Nucleotide flow (`imgt_db/*/nt`).

- Hinge (`H`, `H1`-`H4`), `CHS`, `M`, `M1`, `M2` as alignment targets. Too short for k=3 prefiltering
  (hinge ~15 aa, CHS 2-20); needs a different approach (anchored to neighbouring domains, or direct SSW).
- Isoform consistency: germlines in `gene_db` are membrane-bound (human) / secreted (alpaca); decide how domain output reports them.
- IGHE membrane exon has no IMGT record (~52 aa).
- Mouse has no C genes in `gene_db`; the domain DB adds them.

## Notes

- Dedup counts (records -> unique): human CH1 105->23, CH2 102->29, CH3 21->7, CH3-CHS 91->31, IGKC 5->5, IGLC 18->10.
- `|` is the id separator (3-part split in `multi_species_prefiltering.py`, `multi_species_segment_prefiltering.py`,
  `CSchemeMappingFacade`, `lookup_gene_id`), hence the separate `names` field.
- The Rust extension is not built in this env; `poetry run maturin develop -r` is needed before running tests.

- [ ] HMM leave-one-record-out evaluation against the IMGT gapped numbering (compare SSW on targets); recompute the accuracy tables with one aggregation.
- [ ] Alpaca light chain C domains: no IMGT targets (no SSW IMGT numbering); check the HMM on them.
- [ ] EU/Kabat for mouse and alpaca (only via human homolog, approximate); whole-gene legacy mode still human only.
