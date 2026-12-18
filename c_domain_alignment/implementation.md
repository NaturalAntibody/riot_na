# Per-domain C alignment: implementation log

Companion to `PLAN.md` (plan, decisions, TODO). This file records what is implemented, how, and what was observed.
Status as of 2026-12-11: prototype stage, nothing committed, not wired into the public API.

## 1. Data: IMGT database (`riot_na/databases/imgt_db`)

- Builder: `notebooks/data_processing/imgt_db.py`
  (`poetry run python -m notebooks.data_processing.imgt_db [--cache-dir data/imgt_cache]`).
- Source: IMGT/GENE-DB bulk files `IMGTGENEDB-ReferenceSequences.fasta-{AA|nt}-WithGaps-F+ORF+inframeP`
  (release in `imgt_db/RELEASE.txt`). Species: human, mouse (strain kept in the `species` column), alpaca.
- Layout: `<species>/{aa,nt}/<group>.tsv`, groups IGHV IGKV IGLV IGHJ IGKJ IGLJ IGHD IGHC IGKC IGLC.
  Columns: `gene allele species accession functionality label partial gapped`.
- Records are IMGT's, **unchanged** (no splicing, no splitting, no isoform assembly); the earlier membrane-form
  assembly and CHS split were reverted on purpose to avoid transform errors.
- IGHC records are exon records, labels: CH1 CH2 CH3 CH4 H H1-H4 CHS M M1 M2 and IMGT-merged `H-CH2`, `CH3-CHS`,
  `CH4-CHS`. Light chains: `C-REGION`.
- Verified: aa and nt record keys identical; nt translates to the aa records for all V/C/J (one D record differs by
  an `n` in the source).

## 2. Data: domain targets (`imgt_db/<species>/c_domains.tsv`)

- Builder: `notebooks/data_processing/imgt_c_domains.py`
  (`poetry run python -m notebooks.data_processing.imgt_c_domains`), aa only for now.
- Keeps domain-sized labels: CH1 CH2 CH3 CH4 H-CH2 CH3-CHS CH4-CHS C-REGION. Hinge/CHS/M1/M2 are skipped (TODO).
- All alleles are used; records of one species + label with identical ungapped sequence become one target.
- Columns: `id species locus label names sequence gapped`.
  - `id` = `<species>|<locus>|<first name>:<label>`, e.g. `Homo sapiens|IGH|IGHG1*01:CH2` (the first name is the first
    allele seen in the IMGT file; the species is IMGT's long form, the loader takes only the last part and sets
    the species from the directory).
  - `names` = comma separated list of all alleles with this exact sequence.
  - `gapped` = IMGT-gapped string, kept for the numbering step.
- Counts (targets): human 115, mouse 86, alpaca 21
  (human CH1 23, CH2 29, CH3 7, CH3-CHS 31, CH4-CHS 6, H-CH2 4, IGKC 5, IGLC 10).
- Why `names` and not `A|B`: `|` is the id separator, split into exactly 3 parts in
  `multi_species_prefiltering.py`, `multi_species_segment_prefiltering.py`, `CSchemeMappingFacade.get_mapping`
  and `lookup_gene_id`. Output joins names with `,`.

## 3. Code changes

- `riot_na/data/model.py`: `GeneAA.names: tuple[str, ...] = ()` (default keeps all existing constructors valid;
  tuples are hashable).
- `riot_na/alignment/params.py`: two new entries in `AlignerParams`
  - `c_domain_aa`: copy of `c_aa` (k=3, distance 3, top_n 5, modulo 2, gap extend 5, E 4e-12, length 4,
    identity 0.8, min internal length 50). **Not recalibrated.**
  - `segment_c_domain_aa`: segment variant (k=3, distance 3, top_n 5, modulo 2, min coverage 30, min segment
    length 50, E 4e-12, length 4, identity 0.8). **Not recalibrated.**
- `riot_na/alignment/c_domain_aligner.py` (new):
  - `read_c_domain_genes(species)` loads `c_domains.tsv` into `GeneAA` (name = `<first>:<label>`).
  - `CDomainAlignment(label, names, alignment)`: alignment coordinates relative to the whole query.
  - **Variant A** `CDomainAligner`: a `GeneAlignerAA` over all domain targets (all loci pooled). `align(query)`:
    best hit on a segment, then recurse on the left and right remainders until nothing passes or the remainder is
    shorter than `min_internal_alignment_length`. Coordinates shifted by the segment offset.
  - **Variant B** `CDomainSegmentAligner`: `SegmentGeneAlignerAA` prefilter yields candidate segments; each is
    aligned with `_align_segment_genes_aa`, best hit per segment; overlapping hits resolved greedily by E-value.
    Uses two protected methods of `SegmentGeneAlignerAA`.

## 4. Environment

- The Rust extension was built for Python 3.11 with `poetry run maturin develop -r` (an old cp310 `.so` was
  present). Tests can now run.

## 5. Observations (synthetic human queries, `IGHG1*01` domains, VH from IGHV3-23-like)

| query | A | B |
|---|---|---|
| VH + CH1 + hinge + CH2 + CH3 | CH1 111-209, CH2 224-334, CH3-CHS 334-441 | CH1 111-208, CH2 224-333, CH3-CHS 334-441 |
| VH + CH1 | CH1 111-209 | CH1 111-208 |
| CH2 + CH3 (Fc fusion) | CH2 5-115, CH3-CHS 115-222 | CH2 5-114, CH3-CHS 115-220 |
| VH + IGKC | IGKC 111-218 | IGKC 111-216 |

- Both find every domain, 100% identity, merged names (12-15 alleles for identical CH1/CH2/CH3).
- B clips 1-2 residues at domain ends (segment boundaries from prefiltering); A reaches full length. B would need
  boundary extension to be usable. Real therapeutics have not been tested yet.

## 6. Not done yet (see PLAN.md steps)

- Real therapeutics comparison (CrossMab, VL-CH1, Fc fusions, full chains), mouse and alpaca, baseline comparison
  (baseline is not an oracle: it aligns only the first C domain).
- Threshold recalibration (`python -m scripts.thresholds`).
- Result model (`c_domains`, `c_call` = genes common to all domains), AIRR columns, per-domain IMGT numbering from
  the target's gapped record, NT flow, tests, speed check, packaging.
- Deferred: hinge, CHS, M1/M2 targets; isoform consistency; IGHE membrane exon.

## 7. Therapeutics comparison (`data/therapeutics.csv`, 2256 molecules, AA, human+mouse+alpaca domains)

Script: `c_domain_alignment/compare_therapeutics.py` (writes `compare_therapeutics.tsv`; compares A, B and the current
single-domain `RiotNumberingAA.run_on_sequence`). The current result is NOT an oracle: it aligns only the first C
region after J.

- Molecules with a C call: current 1527, A 2141, B 2141 (the extra ones are mostly mouse C genes, which the current
  gene_db lacks, plus molecules where C follows a second V domain). No molecule has a current C call but no A call.
- A and B give the same domain label list for 2254 of 2256 molecules. Differences:
  - abituzumab heavy chain: A reports two CH2 hits (340-390 is a genuinely duplicated stretch in the sequence), B merges.
  - andecaliximab heavy chain (CH2 truncated to ~75 aa): A finds the partial CH2, B misses it.
- Domain count patterns (A): C-REGION only 1033; CH1+CH2+CH3-CHS 1011; none 115; CH2+CH3-CHS 34; CH1 only 34;
  Fc-fusion/bispecific patterns such as `CH1 CH1 CH2 CH3` (alnuctamab), `CH1 CH2 CH3 CH1` (bexatamig),
  `C-REGION CH1 CH2 CH3` (CrossMab-type), `CH1 CH2 CH3 CH4-CHS` (IgM/IgE-like), `CH2 CH3 CH2 CH3` (Fc dimers).
- Gene-level disagreement of the FIRST domain with the current c_call: 8 molecules.
  - 5 are CrossMab-type heavy chains (bafisontamab, fanastomig, faricimab, obrixtamig, vanucizumab): the current
    code calls IGHG1/IGHG3 for the whole region; per-domain output correctly shows an IGKC (CL) domain first and CH
    domains after it. This is the case the redesign targets.
  - bavunalimab CH2 matches IGHG2 domain (current: IGHG1); bedinvetmab and tamtuvetmab light chains IGLC7 vs
    IGLC1 (near-identical lambda domains, tie-level differences).
- Speed (per molecule, domain step only, all three species pooled): A 1.3 ms, B 0.8 ms. The current figure of 5.8 ms
  is the whole pipeline (V, J, C, numbering) and is not comparable.
- Ends: A returns full-length domain alignments; B clips 1-2 residues at domain ends.

Preliminary conclusion: A is the better variant (more sensitive on truncated domains, exact ends, same labels
elsewhere); B is about 40% faster but needs boundary extension. Keep B only if speed matters after integration.
Open point: thresholds (copied from `c_aa`) still need recalibration with the smaller database.

## 8. API, CLI and numbering (2026-12-18)

- `CDomainAlignerType` (`iterative` | `segment`) in `riot_na/data/model.py`. `create_multidomain_riot_aa` /
  `get_or_create_multidomain_riot_aa` take `c_domain_aligner`; `run_on_file_mp` and the CLI (`--c-domain-aligner`,
  requires `--multiple-domains true` and AA input) pass it on. Default `None` keeps the whole gene C alignment.
- In this mode `create_segment_vjc_aligner_aa(..., align_c=False)` leaves V domains without C; C domains come from
  `CDomainAligner` / `CDomainSegmentAligner` (`create_c_domain_aligner`) run on the whole query.
- Result model: `MultidomainRiotNumberingAA.run_on_sequence` returns V and C entries sorted by position
  (`SegmentedAirrRearrangementEntryAA` + new fields `domain_type`, `c_domain`). `riot_na/api/c_domain_entries.py`:
  - `v_segment_end`: a V segment ends at the first C domain starting inside it, but not before the J alignment ends
    (a C domain may overlap J by a residue or two, then V and C segments overlap by that much);
  - `c_domain_segments`: C segments partition the rest of the query (residues between domains, e.g. hinge, belong to the
    following domain; the last domain of a run ends at the next V segment; a leading C domain starts at residue 1);
  - `build_c_domain_entry`: `c_call` = names joined with `,`, `c_*` alignment fields relative to the entry sequence.
- IMGT numbering per domain (`riot_na/schemes/c_domain_numbering.py`, `CDomainNumberer`): EU/Kabat on the human reference genes (human only), IMGT for all species on the IMGT targets (§14). The
  EU/Kabat path: the domain is
  aligned (SSW, `c_domain_aa` scoring) to the domain slice of the reference gene (IGHG1: CH1, H-CH2, CH2, CH3; IGKC;
  IGLC1; CH3-CHS/CH4/CH4-CHS use the CH3 slice), placed with the whole gene IMGT mapping via `c_scheme_alignment`
  and `produce_c_numbering`. Check: for IGHG1-4, IGKC, IGLC1-3 the per-domain numbering equals the whole gene numbering
  except IGHG2 hinge insertions (CH2_1.3-1.5) and IGHG4 CH3_125. Domains of other isotypes (IGHM, IGHA, ...) are
  aligned to the IGHG1 domain, so only the aligned part is numbered (e.g. IGHM CH2: 36 of 112 residues). EU and Kabat
  are not derived per domain. Both numbering engines use this SSW based C numbering (the profile engine inherits it).
- NOT done: a profile HMM of the C domains for the `profile` engine (would number divergent isotypes completely);
  the nucleotide flow.
- Tests: `tests/test_c_domains.py` (32 tests): synthetic architectures with both aligners, partition of segments,
  per-domain = whole gene numbering, default behaviour unchanged, therapeutics set 1 (all, partition + 99% agreement of
  the first C domain gene with the single domain c_call) and set 2 (non-standard architectures: 8 hand checked
  molecules, plus all molecules outside V+CL / V+CH1+CH2+CH3 with both aligners). Therapeutics tests are skipped when
  `data/therapeutics.csv` is missing. The rest of the suite (7488 tests) passes.
- On all 2256 therapeutics: 34 domain patterns; segments partition the query for every molecule (iterative and segment).

## 9. Default, IGHM CH2 numbering, EU/Kabat per domain (2026-12-18)

- `iterative` is now the default (`create_multidomain_riot_aa`, `get_or_create_*`, `run_on_file_mp`, CLI
  `--c-domain-aligner iterative|segment|none`; `None` / `none` = whole C gene per V domain, the previous behaviour).
  Existing tests of the whole-gene mode (`test_multidomain_alignment.py`, `test_c_numbering.py` multidomain and CLI tests)
  and `tests/regression/multidomain_baseline.py` pass `c_domain_aligner=None` explicitly; the stored baseline pickle stays comparable.
- Why IGHM CH2 had 36 of 112 residues numbered: the alignment to the IGHG1 CH2 reference used the C domain detection
  scoring (gap extend 5, set so linkers are not bridged). IGHM CH2 is about 27% identical to IGHG1 CH2, so a high gap
  extension leaves only a 36 residue ungapped core. The reference alignment now uses the default scoring
  (open 11, extend 1): IGHM CH2 94 of 112, IGHD CH2 88 of 108, IGHM CH3 88 of 106. Check with conserved residues: IMGT
  C23 and C104 are cysteines in 93% and 92% of all 115 human domain targets (87% / 92% before; the remaining misses are
  mostly tiny partial records of IGHM/IGHG3 and IGHE/IGHD CH2/CH3 whose alignment to IGHG1 stops short).
  Still open: local alignment leaves the divergent ends unnumbered (IGHE CH2 67 of 107, IGHD CH3 69 of 108); a glocal
  alignment (the HMM way) would number them.
- EU and Kabat numbering now work per domain too (same reference alignment, `CDomainNumberer.number(..., c_scheme)`;
  EU is undefined for IGLC). Test: per-domain numbering equals whole-gene numbering for IGHG1-4, IGKC, IGLC1-3 in all
  three C schemes (at most 3 differing residues, hinge excluded).

## 10. Gap extension of the C domain aligners reverted to the default (2026-12-18)

- `c_domain_aa` and `segment_c_domain_aa` no longer set `gap_extend_penalty=5`; they use the default AASSWParams
  (open 11, extend 1). The high extension of `c_aa` was introduced so that a local alignment of a whole C gene does not
  bridge linkers between domains; with domains aligned separately (and masked in the iterative aligner) it is not needed.
- Check on all 2256 therapeutics, both aligners, extend 5 vs 1: no difference in domain lists or coordinates.
  Synthetic cases (the CH3 insertion is found by the iterative aligner only, the segment aligner finds a fragment (extend 5) or nothing (extend 1); Fc-(G4S)3-Fc, Fc-G4S-Fc, Fc-Fc direct, truncated CH3 in the middle, CH1-linker-CH1, long linker
  before CH2, 20 residue insertion in CH3): identical results. (A CH2 with a 30 residue deletion leaves two pieces below
  `min_internal_alignment_length` 50 and is not found with either setting.) Default scoring has precomputed Gumbel
  parameters. The reference alignment of the numbering (`CDomainNumberer`) now simply uses the same aligner settings
  (`REFERENCE_ALIGNMENT_PARAMS` removed). Tests for the synthetic cases added.

## 11. Where the segment aligner (variant B) is weaker than the iterative one

Collected for the record; this is why `iterative` is the default.

- Ends are clipped: segments come from k-mer prefiltering, so a domain alignment loses 1-2 residues at the ends (CH1
  97 instead of 98, CL 102 instead of 106 numbered residues). Numbering covers fewer residues.
- Truncated domains are missed: a CH2 cut to 75 residues (andecaliximab heavy chain) is found by iterative only.
- Domains with insertions are missed or fragmented: CH3 with a 20 residue insertion gives a 30 residue fragment (gap
  extend 5) or nothing (extend 1); iterative finds the full CH3 (127 residues aligned, identity 0.84).
- Repeated stretches merge: abituzumab heavy chain has a duplicated CH2 stretch (340-390), iterative reports two CH2
  hits, segment one.
- Segment settings (`min_prefiltering_coverage`, `min_segment_length`) are borrowed from V segmentation and not tuned for
  ~100 residue C domains; the two aligners disagree on the domain list of 2 of 2256 therapeutics.
- Both miss a CH2 with a 30 residue deletion (two halves below `min_internal_alignment_length` 50).
- Advantage of segment: about 40% faster for the C domain step (0.8 vs 1.3 ms per sequence).

## 12. C domain profile HMMs (`scheme_numbering_engine="profile"`)

`riot_na/schemes/profile/c_domain_model.py`: one linear Plan7-like HMM per domain type (CH1, CH2, CH3, CL; IMGT scheme,
95 positions, IMGT 1.x leading insertions). `CDomainNumberer(use_profile=True)` decodes the whole window of a domain (the
API segment: hinge/linker in front is free flank) with Viterbi; EU/Kabat and the SSW engine keep the reference-gene
alignment. Works for every species and isotype (no whole-gene mapping needed). Domains whose conserved cysteines IMGT 23
and 104 are not numbered as such get no numbering.

* Rows: the IMGT numbering of all IMGT domain targets (human, mouse, alpaca) read from the IMGT gapped strings
  (`riot_na/schemes/imgt_gapped.py`, see §13) -> `databases/imgt_db/c_domain_profile_rows.tsv` (CH1 49, CH2 57, CH3 75, CL 19);
  rebuild with `python -m notebooks.data_processing.c_domain_profiles`. (First version: 10 human germline rows self-trained
  with `expand_rows`; replaced, its cysteine metric was in-sample and hid label errors, see §13.)
* Parameters (`C_DOMAIN_PARAMS`) tuned on all domain targets: weak emissions (strength 4; strong emissions make a truncated
  or empty alignment of divergent isotypes cheaper than a full one), costly truncation, 1 nat per flank residue, insertions
  extend with probability <= 0.2 (otherwise a 62 aa IGHG3 hinge is absorbed as an insertion), no insert state after position 1.
* Result over 211 domain targets of 3 species: 0.95-0.99 of residues numbered; C23&C104 in place in 1.00 (expanded rows;
  reference rows alone 0.85 for divergent human isotypes). Divergent isotypes (IGHA/D/E/M) numbered 0.95 vs ~0.6-0.85 SSW.
* Per-domain numbering equals the whole-gene mapping for IGHG1-4/IGKC/IGLC1-3 (tests).

## 13. IMGT gapped strings = ground truth numbering of all domain targets

The `gapped` column of `c_domains.tsv` is the IMGT gapped C-DOMAIN alignment: one column per slot of the IMGT numbering, a
dot where the domain has no residue (trailing dots omitted). Slots in column order: 1.8-1.1, 1-15, 15.1-15.3, 16-31, 34-45,
45.1-45.7, 77-84, 84.1-84.7, 85.7-85.1, 85-96, 96.1-96.2, 97-128 (129, 130, ... for CHS) = 129 columns. So the slot of a
residue is its column (`riot_na/schemes/imgt_gapped.py`, `decode_gapped(gapped, label)`).

* H-CH2 of IGHA/IGHD starts with hinge residues before the domain columns (read as hinge when that puts C23/C104 in place).
* Checks: all 222 targets decode and reproduce their sequence; the decoded positions equal the IMGT-derived whole-gene mapping
  of the human `*01` domains (IGHG1/3/4 CH1/CH2, IGKC, IGLC2: identical; IGHG2 CH2 1.4-1.6 and CH3 38, IGLC1/3 1.4-1.5 differ;
  CHS 129/130 exist only in the gapped strings). Partial records (mostly dots) and a few alleles lacking a cysteine (e.g.
  IGKC*02 C104 -> G) fail the cysteine check and are not used for training.
* **Evaluation of the HMM against this truth (residue label agreement):** the first HMM (rows from 10 germlines + self-training)
  agreed for 0.93 (human) / 0.88 (mouse) / 0.88 (alpaca) of residues, worst IGHD CH3 0.58, IGHM CH1/CH2 0.61 - the earlier
  "coverage / C23&C104" metrics overstated it. Trained on the gapped rows: in-sample 0.998 / 0.997 / 0.951; **leave-one-species-out**
  (train on the other two species) 0.983 / 0.950 / 0.939. Other emission strengths (8, 16, 40) or background pseudocounts were not better.

## 14. SSW IMGT numbering for all species (scheme mappings from the gapped strings)

`scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv` (human 104, mouse 75, alpaca 21 domain targets; `gene_id,label,sequence,scheme_cigar`)
generated from the decoded IMGT gapped strings (`notebooks/data_processing/c_domain_scheme_mappings.py`). `CDomainNumberer` aligns a domain
to the targets of its species and domain type and numbers it with the cigar of the best (`_number_by_targets`). Agreement with the gapped
numbering with the target's own record removed: 0.989 human, 0.989 mouse; alpaca 0.868 (one record per gene). Details and the worst case
(whole gene removed): docs/c_multidomain_numbering_state.md 4b/4c. EU/Kabat remain human only.
