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
