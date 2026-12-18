# C domain alignment and numbering: state and hand-over (temporary README)

Branch `multidomain_alignement`, all work committed locally, **nothing pushed**. Last commits (newest first):
`ab1e04d` profile HMMs for C domains, `3f81aa7` default gap penalties, `d8d2e4e` iterative aligner default + EU/Kabat per
domain, `f39c3b5` API/CLI/numbering/tests, `483a0e2` README IMGT note, `3a77b47` aligners + imgt_db.
Full suite: 7554 passed. The other docs are
`c_domain_alignment/PLAN.md` (plan + TODO) and `c_domain_alignment/implementation.md` (§1-§12, details, measurements); this file lives in tracked `docs/`.

## 1. What exists

Goal: V and **every** C domain (CH1, CH2, CH3, CL, ...) are found and aligned separately; output = segments for V and for
each C domain, which also handles CrossMab and other non-standard therapeutic architectures.

| Piece | Where |
|---|---|
| IMGT germline records, unchanged (`human`, `mouse`, `alpaca`; `aa/`, `nt/`) | `riot_na/databases/imgt_db/` (IMGT release 202649-7); README states IMGT licence/citation |
| Deduplicated domain targets (`id species locus label names sequence gapped`; human 115, mouse 86, alpaca 21) | `imgt_db/<species>/c_domains.tsv`, built by `notebooks/data_processing/imgt_c_domains.py` |
| Aligner A, **iterative** (best hit -> mask -> recurse on left/right remainders) = default | `riot_na/alignment/c_domain_aligner.py` `CDomainAligner` |
| Aligner B, **segment prefilter** (diagonal / segment prefiltering) | same file, `CDomainSegmentAligner` |
| Params | `riot_na/alignment/params.py`: `c_domain_aa`, `segment_c_domain_aa` |
| Segments/entries | `riot_na/api/c_domain_entries.py`, `riot_na/api/multidomain_riot_numbering.py` |
| Numbering per domain | `riot_na/schemes/c_domain_numbering.py` (`CDomainNumberer`) |
| Profile HMMs for C domains | `riot_na/schemes/profile/c_domain_model.py`, rows in `imgt_db/c_domain_profile_rows.tsv` |
| IMGT gapped string decoder | `riot_na/schemes/imgt_gapped.py` |
| IMGT scheme mappings of all domain targets (3 species) | `scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv`, built by `notebooks/data_processing/c_domain_scheme_mappings.py` |
| Tests | `tests/test_c_domains.py` (80 tests) |

## 2. How to use

### Python
```python
from riot_na import get_or_create_multidomain_riot_aa, CDomainAlignerType   # get_or_create_* are cached; args must be hashable
from riot_na.data.model import Scheme, CScheme

riot = get_or_create_multidomain_riot_aa()                       # iterative aligner, SSW numbering
riot = get_or_create_multidomain_riot_aa(c_domain_aligner=CDomainAlignerType.SEGMENT)   # variant B
riot = get_or_create_multidomain_riot_aa(c_domain_aligner=None)  # legacy: whole C gene on the V alignment
riot = get_or_create_multidomain_riot_aa(scheme_numbering_engine="profile")   # HMM numbering (V and IMGT C domains)
entries = riot.run_on_sequence("name", seq, Scheme.IMGT, c_scheme=CScheme.IMGT)   # or EU / KABAT
for e in entries:                       # sorted by segment_start; V and C partition the query
    e.domain_type                       # "V" or "C"
    e.c_domain                          # "CH1", "CH2", "H-CH2", "CH3-CHS", "C-REGION", ... (C entries)
    e.c_call                            # genes common to the domain targets (names joined by ",")
    e.c_scheme_residue_mapping, e.c_positional_scheme_mapping   # numbering (positions relative to the entry sequence)
```
`c_domain_aligner` is accepted by `create_*`/`get_or_create_multidomain_riot_aa` and `run_on_file_mp` (after the existing
args). `c_genes_organism=Organism.X` forces the species whose domain targets are used (default: species of the V alignment
/ `DEFAULT_SPECIES`).

### CLI
```bash
riot_na -f in.fasta --input-type aa --multiple-domains true --c-scheme imgt                 # iterative (default)
riot_na ... --c-domain-aligner segment        # variant B
riot_na ... --c-domain-aligner none           # legacy whole-gene C alignment
riot_na ... --scheme-numbering-engine profile # HMM numbering
```
`--c-domain-aligner iterative|segment` outside `--multiple-domains` + AA input is an error.

### Parameters of the C domain aligners (`DEFAULT_ALIGNER_PARAMS`)
```python
from riot_na.alignment.params import DEFAULT_ALIGNER_PARAMS as P
p = P.with_param("c_domain_aa.thresholds.min_seq_identity", 0.6)       # iterative: identity filter
p = p.with_param("c_domain_aa.prefiltering.kmer_size", 4)
p = p.with_param("segment_c_domain_aa.prefiltering.min_segment_length", 40)   # variant B
riot = get_or_create_multidomain_riot_aa(params=p)
```
Current values: both copy the `c_aa` thresholds (E-value 4e-12, length 4, identity 0.8, `min_internal_alignment_length` 50;
k-mer 3, distance 3, top_n 5, modulo 2); segment variant: `min_prefiltering_coverage` 30, `min_segment_length` 50.
SSW scoring is the default (gap open 11 / extend 1, no override any more; an earlier gap-extend 5 was removed because it
changed no result on 2256 therapeutics and hurt numbering of divergent domains).
Thresholds are E-values from bit scores: changing scoring means recalibrating them (Gumbel parameters in
`riot_na/data/gumbel_params.json`; ALP cannot compute them for very low gap penalties).

### Profile HMM (C domains) parameters
`C_DOMAIN_PARAMS` in `c_domain_model.py` (a `ProfileParams`, extended with `flank_cost`, `prior_lead`,
`max_insert_extension` in `riot_na/schemes/profile/params.py`):

| Param | Value | Meaning |
|---|---|---|
| `emission_strength` | 4 | weak emissions; the default 40 makes truncated/empty alignments of divergent isotypes cheaper than full ones |
| `transition_strength` | 20 | |
| `prior_dd` | 0.1 | |
| `truncation_cost_per_position` / `truncated_end_cost` | 3 / 20 | cost of starting after position 1 / ending before 95 |
| `flank_cost` | 1.0 | nats per free N-flank residue before the domain (0 = free) |
| `prior_lead` | 0.05 | prior weight of 0..8 IMGT 1.x leading insertions |
| `max_insert_extension` | 0.2 | cap of insertion-extend probability (stops a long hinge being absorbed as insertion) |

Rebuild after changing `c_domains.tsv` or parameters that shape the rows:
`poetry run python -m notebooks.data_processing.c_domain_profiles` (rewrites `c_domain_profile_rows.tsv`; without that file the
model falls back to the 10 reference germline rows only, which is clearly worse for divergent isotypes: C23&C104 0.85).
Models can be evaluated with `viterbi(c_domain_models()[domain], query)` + `residue_mapping_of`; scratch evaluation scripts
used for tuning are not in the repo.

## 3. Behaviour to know

- Segments partition the query. V segment ends with the J alignment when a C domain starts inside it (V and C may overlap by
  ~2 residues at J/C); C segment starts where the preceding V segment/C alignment ends (hinge/linker belongs to the *following*
  domain); leading C domain starts at residue 1; last C domain of a run extends to the next V segment.
- V entries carry no C fields in this mode (`align_c=False`).
- C entry fields: alignment of the domain to its target (`c_*_aa`), `domain_type`, `c_domain`.
- Iterative (A) vs segment (B) agree on 2254/2256 therapeutics; A is more sensitive and has exact ends. B is ~40% faster,
  but clips ends, misses truncated CH2 (andecaliximab), fragments CH3 with a 20-residue insertion, merges duplicated CH2
  (abituzumab); its segment settings are borrowed from V (§11 of implementation.md).
- Numbering SSW way: domain aligned to a human reference domain slice (IGHG1 CH1/H-CH2/CH2/CH3, IGKC, IGLC1; CH3-CHS/CH4/CH4-CHS
  use CH3) and placed with the whole-gene scheme mapping -> works for IMGT, EU, Kabat, **human only**. (IMGT: replaced, for all species, by alignment to the species' IMGT targets, see 4c; the reference-gene path remains for EU and Kabat.) Equals whole-gene
  numbering for IGHG1-4/IGKC/IGLC1-3 (<= 3 residues differ: IGHG2 hinge-adjacent 1.3-1.5, IGHG4 CH3_125).
- Numbering HMM way: IMGT scheme only; every species/isotype; window = segment, residues before the domain are flank.
  A domain whose conserved cysteines IMGT 23 and 104 are not numbered as such gets **no** numbering.

## 4. Caveats and limitations

1. **Amino acid flow only.** Nucleotide (`imgt_db/*/nt`) C domain alignment is not done (PLAN.md TODO); NT input in
   multidomain mode still uses the old path.
2. **Thresholds not recalibrated.** `c_domain_aa`/`segment_c_domain_aa` copy `c_aa` values. Use `python -m scripts.thresholds`
   (gitignored tooling, candidate parquets may predate current params; recollect).
3. **Targets skipped on purpose:** hinge (except where a domain target contains it, `H-CH2`), CHS, M1/M2 membrane exons. Hinges
   are therefore not aligned/numbered; they appear only inside the following domain's segment. IGHE membrane exon open.
4. **Identical genes share one target** (names list); `c_call` is the names common to the domain targets, joined by `,`
   (the id separator is `|` which prefiltering splits on; hence `GeneAA.names`). Isoform consistency across domains
   (e.g. CH1 says IGHG1, CH3 says IGHG3) is not checked/reported.
5. **EU and Kabat C numbering are human only** (defined on human sequences; the whole-gene tables exist for IGHG1-4, IGKC, IGLC only).
   IMGT numbering works for all three species on both engines: SSW (alignment to the species' IMGT targets, 4c) and HMM. A
   mouse/alpaca EU/Kabat numbering could only be derived through the human homolog (target IMGT position -> human reference
   position -> EU/Kabat), approximately; not done.
6. **Divergent isotype ends (SSW):** coverage lower for IGHE CH2 (67/107), IGHD CH3 (69/108), IGHM CH2 (94/112); over 115 human
   targets: numbered 0.95, C23 0.93, C104 0.92. Profile engine: 0.95-0.99.
7. **HMM rows = IMGT gapped numbering of the targets** (CH1 49, CH2 57, CH3 75, CL 19 unique rows). Residue label agreement with
   IMGT: in-sample 0.998 (human) / 0.997 (mouse) / 0.951 (alpaca); leave-one-species-out 0.983 / 0.950 / 0.939 (tested in
   `tests/test_c_domains.py`, > 0.9). Earlier coverage and C23&C104 numbers were misleading (the first self-trained model agreed
   with IMGT for only 0.88-0.93 of residues). Records that are partial or lack a conserved cysteine are not used for training;
   the CHS tail (129+) and hinge residues of IGHA/IGHD H-CH2 are not modelled. Alpaca is the weakest (21 targets).
8. **HMM tuning is empirical** (sweeps over emission strength, truncation costs, pseudocounts on domain targets >= 90 aa).
   `flank_cost` 1.0 and `max_insert_extension` 0.2 were set to fix IGHG3 (62 aa hinge) and leading insertions; other long
   linkers/repeats resembling a domain start may still be mis-absorbed. No insert state after position 1 by design.
9. **HMM windows:** the model needs the window passed by the API (segment). Calling `CDomainNumberer.number` with only the aligned
   part works for the SSW path; for the profile path it is also fine but loses the IMGT 1.x leading insertions if the window is
   cut at the alignment start (local alignments often leave out the first CH1 residues; the API segment includes them).
10. **Not numbered by HMM:** CH4/CH3-CHS/CH4-CHS use the CH3 model, H-CH2 the CH2 model; CH3 positions 129/130 (IMGT, 97 positions
    for CH3) are not modelled (95 positions), so the end of CH3 beyond 128 is not numbered. Domain types of other species with
    other architectures (e.g. alpaca hinge-less CH1, mouse IGHD/IGHE variants) are covered only as far as the targets expand.
11. **Legacy mode** (`c_domain_aligner=None`) still exists and is used by `tests/test_multidomain_alignment.py`,
    `tests/test_c_numbering.py` and `tests/regression/multidomain_baseline.py` (they pass `None` / `--c-domain-aligner none`).
12. Species without C genes get no C call in legacy mode; in domain mode the targets of the species chosen are used.
    `c_genes_organism` other than the V species prints a warning (identity filter 80%).
13. **Therapeutics tests** need `data/therapeutics.csv` (gitignored) and skip without it. Set 1: all 2256 molecules (segments
    partition the query, > 99% gene agreement of the first domain with old c_call, compared on gene prefix); set 2: 8 hand-checked
    non-standard molecules + all non-standard with both aligners. The old baseline is not an oracle.
14. **Speed** of the iterative aligner on long multi-domain sequences and of the Viterbi (numpy, ~110 positions per domain) not
    measured/optimised; packaging of `c_domain_profile_rows.tsv` and `imgt_db` in the wheel (pyproject include) not checked.
15. **Not pushed / not reviewed.** No PR yet; commit history is local; pre-commit hooks pass (isort/black/pylint/flake8/mypy,
    commitizen). Commits need `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>` per our convention; never `--no-verify`.

## 4b. IMGT gapped strings: decoder, comparison with the whole-gene mapping, exclusions (details)

Code: `riot_na/schemes/imgt_gapped.py` (`decode_gapped`, `IMGT_GAPPED_SLOTS`, `GappedDomain`), rows for the HMMs in
`riot_na/schemes/profile/c_domain_model.py` (`row_of_gapped`, `gapped_rows`). Tests: `tests/test_c_domains.py`
(`test_gapped_*`, `test_profile_agrees_with_imgt_numbering_of_held_out_species`).

### Layout of a gapped string
One column per slot, `.` = no residue, trailing dots omitted: 1.8-1.1 | 1-15 | 15.1-15.3 | 16-31 | 34-45 | 45.1-45.7 |
77-84 | 84.1-84.7 | 85.7-85.1 | 85-96 | 96.1-96.2 | 97-128 (129 columns), then for CHS records (CH3-CHS, CH4-CHS) 129, 130,
... (up to 148 for the IGHM/IGHA tailpiece; the decoder allows up to 159). Positions 32, 33 and 46-76 do not exist in a C domain.
Every one of the 222 targets (human 115, mouse 86, alpaca 21) fits, and the decoded residues rebuild the record sequence.
H-CH2 records of IGHA/IGHD start with hinge residues in front of the domain columns (`GappedDomain.hinge`); they are read as hinge
if that puts C23/C104 in place (otherwise the plain reading).

### Differences between the decoded gapped strings and the repo's whole-gene mapping (human `*01` records)
Compared per domain and position for IGHG1-4, IGKC, IGLC1-3 (domains of IGHG1/3/4 CH1/CH2, IGKC and IGLC2 are identical):

| Gene / domain | Positions | Gapped string | Whole-gene mapping (`c_scheme_mapping.csv`) | Cause |
|---|---|---|---|---|
| IGHG1, 2, 3, 4 CH3-CHS | CH3_129, CH3_130 | G, K | none | the mapping stops at 128 (CHS positions are not numbered); not a conflict |
| IGHG2 CH2 | CH2_1.6 / 1.5 / 1.4 | 1.6 A, 1.5 P, 1.4 gap | 1.6 gap, 1.5 A, 1.4 P | IMGT's gapped string leaves a gap *inside* the leading insertion (aligned to the IGHG1 CH2 start), the mapping packs the same three residues towards position 1. Same residues, different slots |
| IGHG2 CH3 | CH3_38 | A | S | residue differs, not the numbering: the repo's single IGHG2 germline has the `SDIS...` variant (IGHG2*06) while the gapped record of IGHG2*01 etc. has `SDIA...` |
| IGLC1, IGLC3 | CL_1.5 / CL_1.4 | no residue | G, Q | the mapping numbers the first two residues of lambda C (`GQ...`) as insertions 1.5, 1.4; the gapped string has no residues there (not investigated why: the gapped record and the whole-gene mapping disagree on these two residues) |

All other positions (> 98 % of residues) are identical. So the SSW reference numbering and the IMGT gapped numbering agree
on the reference genes except for these leading-end placement differences, which are in the part of the IMGT table that is a convention.
Which of the two is "right" for these slots was not decided (the HMM trained on the gapped strings follows the gapped strings).

### Records excluded from HMM training (`gapped_rows`)
Criteria: conserved cysteines IMGT 23 and 104 both `C` in the decoded positions, and all 95 positions accounted for
(M + D = 95). 200 of the 222 targets pass (and all 200 are distinct rows); the 22 excluded are:

| Species | Record (label) | Residues | C23 / C104 | Reason |
|---|---|---|---|---|
| human | IGHG3*02 CH1 | 11 | none / none | partial record (111 dots) |
| human | IGHG3*02 CH2 | 17 | none / none | partial (100 dots) |
| human | IGHG3*02 CH3-CHS | 11 | none / none | partial (120 dots) |
| human | IGHGP*02 CH3-CHS | 26 | L / none | partial (26 residues, 8 dots) |
| human | IGHM*02 CH1 | 17 | none / none | partial |
| human | IGHM*02 CH2 (two records) | 17 / 82 | none / none, C / none | partial |
| human | IGHM*02 CH3 (two records) | 25 / 43 | none / C, C / none | partial |
| human | IGLC2*03 C-REGION | 35 | none / C | partial |
| human | IGKC*02 C-REGION | 107 | C / **G** | full record, real allele variant (C104 -> G, `...KVYAGEVTHQG...`) |
| mouse | IGHA*02 H-CH2 | 68 | C / none | partial |
| mouse | IGHD*03 CH3 | 107 | F / E | full length, C23/C104 are not cysteines (cause not checked: divergent domain or shifted columns) |
| mouse | IGHE*06 CH1, CH2, CH3, CH4-CHS | 91 / 107 / 107 / 117 | D/H, F/K, V/V, N/H | CH4-CHS of IGHE*06 has no leading dots while IGHE*04 (same sequence region) has four, so the columns look shifted; the other IGHE*06 domains were not inspected |
| mouse | IGHG1*03 and IGHG1*04 CH1; IGHG1*03, IGHG1*04 CH3-CHS | 97, 107 | G/H, D/H | cause not checked (cysteines not at 23/104: shifted columns or divergent allele) |
| mouse | IGHG2A*03 CH2, CH3-CHS | 110, 107 | V/V, D/H | cause not checked |

Notes:
* "Partial" = most columns are dots (e.g. 111 dots of 122); they carry too few residues to be a row.
* The mouse records that fail the cysteine test were not investigated individually; their sequences are in the targets (and are aligned
  and numbered by the HMM trained on the other alleles), only their own numbering is not used for training or as ground truth.
  If they are required as truth, check them on imgt.org.
* Dedup: identical rows are kept once per domain (CH1 49, CH2 57, CH3 75, CL 19 unique rows in `c_domain_profile_rows.tsv`).
* The evaluation of the numbering engines against the gapped truth uses only records that pass the cysteine test, so figures
  are not affected by these records.

### How accurate are the numbering engines against this truth (label agreement per residue, positions <= 128)
| | human (104 domains) | mouse (75) | alpaca (21) |
|---|---|---|---|
| HMM, trained on the gapped rows, in-sample | 0.998 | 0.997 | 0.951 |
| HMM, leave-one-species-out | 0.983 | 0.950 | 0.939 |
| **SSW** reference alignment to human IGHG1 / IGKC / IGLC1 (numbering gate for species disabled for this test) | 0.917 | 0.812 | 0.847 |

SSW per-domain (reference-gene variant): median 1.0 for human (27 of 104 domains < 0.9: the divergent isotypes IGHM/IGHD/IGHE/IGHA,
e.g. IGHD CH3 0.52, IGHM CH3 0.57, IGHE CH2 0.41), median 0.82 for mouse (41 of 75 < 0.9; mouse IGHM CH2 0.27, IGHE CH2 0.40, IGHM CH1 0.44),
0.83 for alpaca (11 of 21). That is why SSW numbering of non-human domains against the human reference was not enabled.

### SSW numbering on the IMGT targets of the species (implemented, all species, IMGT scheme) - see section 4c
Instead of the human reference the domain is aligned to all IMGT targets of its species and domain type and numbered with the
cigar of the best one (`scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv`). Label agreement with the gapped truth,
each target numbered with a part of the target set removed:

| Targets removed | human (104) | mouse (75) | alpaca (21) |
|---|---|---|---|
| none (the target itself is present: not informative) | 0.999 | 1.000 | 0.997 |
| only the record itself (other alleles / genes remain) | 0.989 | 0.989 | 0.868 (one record per gene: = next row) |
| all records of the same gene and domain (new isotype / gene, worst case) | 0.912 | 0.815 | 0.868 |

The worst case includes IGKC, where removing the gene removes the only light chain kappa target (agreement 0 for those
records), so it is dominated by genes without any homologue left. For queries of known genes (alleles, therapeutics with
human/mouse constant regions) the second row is the relevant one. The HMM numbers such domains at 0.98 / 0.95 / 0.94 when a
whole species is held out (and does not depend on a close target).

## 4c. SSW numbering of C domains in IMGT, all species (implemented)

* Data: `riot_na/databases/scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv` (human 104, mouse 75, alpaca 21 rows; columns
  `gene_id,label,sequence,scheme_cigar`), built by `python -m notebooks.data_processing.c_domain_scheme_mappings` from the IMGT gapped
  strings (`imgt_gapped.numbered_part`). Cigar over the 95 positions (M/D/I, convention of `c_scheme_mapping.csv`); `sequence` = residues
  on positions <= 128 (hinge in front of H-CH2 and CHS tail left out, i.e. CHS 129+ and IGHA/IGHD hinge residues are not numbered).
  Only records that pass the cysteine test are written (the 22 excluded ones in 4b).
* Code: `CDomainNumberer._number_by_targets` (`riot_na/schemes/c_domain_numbering.py`): SSW (`c_domain_aa` scoring, no
  thresholds) of the domain's aligned part against all targets of its species/locus/domain type (CH1, CH2 incl. H-CH2, CH3 incl.
  CH3-CHS/CH4/CH4-CHS, CL), best score wins, `c_scheme_alignment` + `produce_numbering` + `fix_imgt_c_numbering`.
* Used for `c_scheme=IMGT` with the `ssw` engine, any species. `profile` engine: HMM. EU/Kabat: human reference-gene path, other species
  not numbered (None).
* Behaviour changes vs before: human IMGT per-domain numbering now comes from the gapped strings, so it follows them where they differ from
  the whole-gene tables (4b table); non-human domains get IMGT numbering with the SSW engine too.
* Tests: `test_c_domain_scheme_mapping_files`, `test_ssw_numbering_of_domains_not_in_the_targets` (every 3rd target removed from the target
  set, > 0.97 agreement human and mouse), `test_profile_numbering_through_the_api_numbers_non_human_c_domains`.
* Limits: one record per alpaca gene (no allele neighbours: a new alpaca gene is numbered at ~0.87); whole genes (legacy mode,
  `c_domain_aligner=None`) still only have human mappings; a domain whose best target is distant (new isotype) is numbered less well
  than by the HMM.

## 4d. Evaluation details: metric, in-sample HMM, why alpaca is lower

**Metric (all tables above).** Truth = the position labels of the decoded gapped string of a target that passes the cysteine test (positions <= 128,
no hinge/CHS tail), e.g. `CH2_45.3 -> K`. The target's own sequence is numbered by the engine; a truth pair is correct only if the engine gives the
same residue on the same label. Score = correct / truth pairs. Unnumbered residues count as wrong, extra numbered residues are not penalised
(no precision). Queries are the target records themselves (no flanks), so real queries with flanks may do worse at the ends.
Two aggregations were used: *pooled over residues* (HMM and SSW-reference rows of the first table, the tests) and *mean of per-domain fractions*
(the SSW-on-targets table); for HMM in-sample both give the same figures (0.998 / 0.997 / 0.951), the others were not recomputed in both ways.

**HMM trained on all targets, every target numbered (in-sample), comparable to SSW "none removed":**
human 0.998 (4 domains < 1: IGHE CH2 0.88, IGHG2 CH2 0.98 - probably the 1.4-1.6 leading placement, not checked), mouse 0.997 (7 < 1:
IGHE CH3 0.86, IGLC4*02 0.96), alpaca 0.951 (7 of 21 < 1: IGHM CH1 0.74, IGHA CH2 0.81, IGHM CH3 0.83, IGHE CH3 0.86, IGHM CH4-CHS 0.89,
IGHE CH1 0.90, IGHM CH2 0.96). SSW with the exact record present: 0.999 / 1.000 / 0.997. SSW copies the record's cigar; the HMM compresses a
domain type into one model and misses divergent isotypes. **Not done:** HMM leave-one-record-out (retrain without each target), the direct
counterpart of the SSW leave-one-record-out row; only leave-one-species-out exists (0.983 / 0.950 / 0.939).

**Why alpaca is lower (SSW, record itself removed = whole gene removed, one record per gene).** Alpaca has only 5 CH1, 7 CH2, 9 CH3 targets
(human 21 / 30 / 40, mouse 23 / 20 / 26) and **no light chain targets at all** (alpaca light chain C domains get no SSW IMGT numbering; the HMM
could number them, untested). IgG subclasses (IGHG1A, IGHG1B, IGHG2B, IGHG2C) are 86-97 % identical to each other, so they score 1.0 (two at 0.991).
IGHA / IGHM / IGHE have no similar neighbour left (best remaining target 27-51 % identity): IGHM CH1 0.43 (39 % to IGHG1A CH1), IGHM CH2 0.71, IGHA CH2 0.72,
IGHM CH4-CHS 0.74, IGHA CH3-CHS 0.76, IGHE CH2 0.77, IGHA CH1 0.78, IGHE CH1 0.81, IGHE CH3 0.81, IGHM CH3 0.82, IGHE CH4-CHS 0.89. The 0.868 mean
mixes 11 domains near 1.0 with 10 in the 0.4-0.9 range; human and mouse keep allele neighbours after the removal, so the figures are not comparable.
For a known alpaca gene the SSW number is ~0.997; for a new IGHA / IGHM / IGHE-like domain expect 0.4-0.9 (use the HMM).

## 5. Suggested next steps (PLAN.md TODO order)

1. Recalibrate thresholds for the domain aligners.
2. Nucleotide flow on `imgt_db/*/nt`.
3. Hinge / CHS / M1-M2 targets and isoform consistency; IGHE membrane exon.
4. Leave-one-record-out validation of the HMM (compare with SSW 0.989 / 0.989 / 0.868), recompute all tables with one aggregation, add CH3 positions 129/130, consider EU/Kabat via a human homolog; alpaca light chain C domains (no targets: SSW does not number them).
5. Speed check and packaging of data files; then PR.

## 6. Quick commands

```bash
poetry run pytest tests/test_c_domains.py -p no:icdiff --color=no -q     # ~90 s; 'profile' tests ~1 s: -k profile
poetry run pytest                                                         # full suite (~100 s)
poetry run pre-commit run --all-files
poetry run python -m notebooks.data_processing.imgt_c_domains            # rebuild c_domains.tsv
poetry run python -m notebooks.data_processing.c_domain_profiles         # rebuild HMM rows from the gapped strings (after c_domains.tsv)
poetry run python -m notebooks.data_processing.c_domain_scheme_mappings  # rebuild the IMGT scheme mappings of the targets (after c_domains.tsv)
python c_domain_alignment/compare_therapeutics.py                         # A vs B on therapeutics (writes .tsv next to it)
```
