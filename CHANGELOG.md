# CHANGELOG


## v6.0.0 (2026-12-10)

### Bug Fixes

- **scheme_mappings**: Place the 7-residue FR1 deletion of mouse IGKV-7BE5 at IMGT positions 4-10
  ([`3af3c9e`](https://github.com/NaturalAntibody/riot_na/commit/3af3c9e5438dde3c83e5ac0358c15e536254512d))

- **scheme_mappings**: Move the FR1 gap of mouse IGKV-3DQK from IMGT position 9 to 10
  ([`962fb18`](https://github.com/NaturalAntibody/riot_na/commit/962fb182cdcbe44bc637a7e981d4615d41d56bbd))

- **scheme_mappings**: Re-lay the CDR2 gaps of 11 alpaca germlines by the scheme rule
  ([`a25b388`](https://github.com/NaturalAntibody/riot_na/commit/a25b3888885503380ea76d49407b6ebdf42710bf))

- **scheme_mappings**: Place the gap of one-residue-short mouse kappa CDR-L1 at the insertion site
  ([`0d1c666`](https://github.com/NaturalAntibody/riot_na/commit/0d1c6669d058681a954ab39b782682abdfbcf131))

- **scheme_mappings**: Correct mouse IGKV-7BE5 scheme mappings in all schemes
  ([`e396216`](https://github.com/NaturalAntibody/riot_na/commit/e3962167f5216326dc335efee87c29dc3cea7f7a))

- **multidomain**: End domains at the extended V start of the next domain, without overlaps
  ([`b95a439`](https://github.com/NaturalAntibody/riot_na/commit/b95a4391f1741c374c28ee43ffe7b21c460b04d9))

- **multidomain**: Report reverse complemented query of domains on the opposite strand
  ([`2b65ba1`](https://github.com/NaturalAntibody/riot_na/commit/2b65ba103964b3d3f82f451722178b81cfc5db64))

### Build System

- Switch ssw-aligner and alp dependencies to PyPI
  ([`f4eb039`](https://github.com/NaturalAntibody/riot_na/commit/f4eb039949cb540507754550f6ada30f1ca6c3e6))

- Rename Rust extension to riot_prefiltering, upgrade dependencies and CI
  ([`a6dd081`](https://github.com/NaturalAntibody/riot_na/commit/a6dd08121dfabc7086e14ade0c7e5ed8d25129db))

### Documentation

- **scheme_mappings**: Summarise the germline scheme mapping fixes and track docs/
  ([`b2ccb2e`](https://github.com/NaturalAntibody/riot_na/commit/b2ccb2e011cd3634c5e199d6a679089bf705f282))

- **scheme_definitions**: Explain that Kabat and Chothia CDR ranges differ by design
  ([`ee271f6`](https://github.com/NaturalAntibody/riot_na/commit/ee271f6015c1410c448aa4840f3ece6226e5b523))

- Add table of contents to README
  ([`cfe6d95`](https://github.com/NaturalAntibody/riot_na/commit/cfe6d95fcf77672e88c177e13acd194cf4a94dff))

- Document C numbering, multidomain API, AlignerParams and migration from 5.x
  ([`4a96f38`](https://github.com/NaturalAntibody/riot_na/commit/4a96f38227fcc8f7d091872ecdcd9fecb35f2c5d))

### Features

- **alignment**: Align equal-score V start and J end residues with extend_alignment
  ([`e48952e`](https://github.com/NaturalAntibody/riot_na/commit/e48952e6b335542312e0177153d51d46524b9c1b))

- **alignment**: C genes organism, AlignerParams, E-value and Gumbel recalibration
  ([`858a858`](https://github.com/NaturalAntibody/riot_na/commit/858a858e5a9720941f1ebedc18956555f85df643))

- Number and annotate constant regions, align to selected germlines
  ([`0049f91`](https://github.com/NaturalAntibody/riot_na/commit/0049f91f4b0159dccf23baef419946960ee789a6))

### Refactoring

- Separate single domain and multidomain numbering flows
  ([`761cf59`](https://github.com/NaturalAntibody/riot_na/commit/761cf59c69efd495815daae045d96f3db055ebaf))

BREAKING CHANGE: `return_all_domains` is removed from `create_riot_aa`, `create_riot_nt`, `get_or_create_riot_aa`,
  `get_or_create_riot_nt` and `run_on_sequence`; use `create_multidomain_riot_aa` /
  `create_multidomain_riot_nt` instead. `use_segment_aligner` is removed from `create_vjc_aligner_aa` /
  `create_vdjc_aligner_nt` (use `create_segment_vjc_aligner_aa` / `create_segment_vdjc_aligner_nt`).
  `run_on_sequence` arguments after `extend_alignment` are keyword-only.

### Testing

- Tests of C numbering, gene selection, aligner params, Gumbel and regression baselines
  ([`3dc0352`](https://github.com/NaturalAntibody/riot_na/commit/3dc03527939eecf678e2268bf6f4a4ae6803a734))

### Breaking Changes

- `return_all_domains` is removed from `create_riot_aa`, `create_riot_nt`, `get_or_create_riot_aa`,
  `get_or_create_riot_nt` and `run_on_sequence`; use `create_multidomain_riot_aa` /
  `create_multidomain_riot_nt` instead. `use_segment_aligner` is removed from `create_vjc_aligner_aa` /
  `create_vdjc_aligner_nt` (use `create_segment_vjc_aligner_aa` / `create_segment_vdjc_aligner_nt`).
  `run_on_sequence` arguments after `extend_alignment` are keyword-only.


## v5.3.1 (2026-11-18)

### Build System

- Switch ssw-aligner from git to PyPI dependency.
  ([`8e511e3`](https://github.com/NaturalAntibody/riot_na/commit/8e511e33f84d6992a6fa18f73f374a07fe694fee))

### Testing

- **regression**: Add multidomain therapeutics baseline
  ([`f55be0b`](https://github.com/NaturalAntibody/riot_na/commit/f55be0beb795081ba7ff6e7b3ef049c4af322fa4))

Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>

- **regression**: Added comparing different versions of pkl
  ([`4573a32`](https://github.com/NaturalAntibody/riot_na/commit/4573a325d12beb1a4abcf0c47430cdcfa42d094f))

- **regression**: Extracted common functions to separate module
  ([`fd92a8a`](https://github.com/NaturalAntibody/riot_na/commit/fd92a8ae26c300475b36e4a8c040c36eac441e71))

- **regression**: Fix imports
  ([`6c0d71b`](https://github.com/NaturalAntibody/riot_na/commit/6c0d71bef4c40cd4d1efcba2fb6b168e6b5f1db3))

- **regression**: Logging and result saving improvements
  ([`0766ef6`](https://github.com/NaturalAntibody/riot_na/commit/0766ef6ae2c1c3dc452fbfd8253c9034886d3d8f))


## v5.3.0 (2026-07-24)

### Bug Fixes

- Added more explicit degenerate aa translation tests
  ([`fed815c`](https://github.com/NaturalAntibody/riot_na/commit/fed815ccfa7ae11072959f414eb8099971c21275))

- Added uracyl support
  ([`d131134`](https://github.com/NaturalAntibody/riot_na/commit/d1311347589c41019aed5977afb25215b4c53d1a))

- Drop runtime biopython dependency
  ([`14face7`](https://github.com/NaturalAntibody/riot_na/commit/14face722017cd25cd3d1140c58996f436ae78df))

Replace SeqIO/Seq.translate with local FASTA parsing and standard-code NT -> AA translation. Keep
  biopython as a dev baseline for translate regression tests; prune unused dev deps.

### Continuous Integration

- Downgrade mypy
  ([`b708a03`](https://github.com/NaturalAntibody/riot_na/commit/b708a0354838644e1258dec32ff66db738a189cb))

- Pin pre-commit tools to venv versions
  ([`a60bb49`](https://github.com/NaturalAntibody/riot_na/commit/a60bb49ea97f7118bea55da8fd4ceb52d502892c))

### Features

- Replace scikit-bio with extracted ssw-aligner
  ([`2f5316b`](https://github.com/NaturalAntibody/riot_na/commit/2f5316b6ffcdd7f2bc191a2300b7961ee13be3cb))

### Refactoring

- Extracted translation logic to separate module
  ([`5abb78a`](https://github.com/NaturalAntibody/riot_na/commit/5abb78a2a2adaf659a51e092a0c5a45438235ff2))

- Fixed pre-commit configuration
  ([`4400ca0`](https://github.com/NaturalAntibody/riot_na/commit/4400ca0efc94c4c557db640cf0bd8d90aee69e25))

- Pre-commit fixes
  ([`8b776e0`](https://github.com/NaturalAntibody/riot_na/commit/8b776e00c022b9c09874d3980b5621f85fc00427))

### Testing

- Added NGS regression tests
  ([`32c0b49`](https://github.com/NaturalAntibody/riot_na/commit/32c0b49d5dd3f425e97ab00d921feb33c468d5e8))


## v5.2.0 (2026-07-22)

### Features

- **api**: Add scheme mapping utils and tests
  ([`3bec145`](https://github.com/NaturalAntibody/riot_na/commit/3bec1450d7e424cab0dc6274317b46e0f84ee420))

Add helpers to group scheme residues by region and convert insertion positions to IMGT letter
  notation. Document existing api/utils functions and cover them with integration tests.


## v5.1.0 (2026-07-03)

### Documentation

- Updated README.md - definitions and types for locus and locus_species
  ([`7584fb3`](https://github.com/NaturalAntibody/riot_na/commit/7584fb328a7316f3c24b2d5b6a6cbc01dadce523))

### Features

- Add extended alignment fields for consistent scheme mapping indexing
  ([`f1e877a`](https://github.com/NaturalAntibody/riot_na/commit/f1e877aa613a2e0476ffcb744b6b64a9c330f06d))

Add three new optional fields to AirrRearrangementEntryAA: - sequence_start_aa_extended: 1-based
  start position in sequence_aa when extend_alignment=True - sequence_end_aa_extended: end position
  in sequence_aa when extend_alignment=True - sequence_alignment_aa_extended: slice of sequence_aa
  covering the extended range

When extend_alignment=False, these fields are None. When extend_alignment=True, these fields provide
  alignment boundaries consistent with scheme_residue_mapping and positional_scheme_mapping key
  space, resolving confusion when using extended alignments with positional mappings.

The extended fields account for residues prepended/appended by force_n_terminus_matches and
  force_c_terminus_matches during scheme alignment, ensuring: - sequence_alignment_aa_extended
  aligns with positional_scheme_mapping positions - sequence_start_aa_extended <=
  v_sequence_start_aa (N-terminus coverage) - sequence_end_aa_extended >= j_sequence_end_aa
  (C-terminus coverage)

Changes: - Add fields to AirrRearrangementEntryAA data model - Update AirrBuilderAA to store and
  compute extended fields - Pass extend_alignment flag from riot_numbering.py API - Document fields
  in README (AA pipeline section) - Add test coverage for extend_alignment behavior


## v5.0.3 (2026-04-08)

### Bug Fixes

- Remove blosum dependency
  ([`2dde6c1`](https://github.com/NaturalAntibody/riot_na/commit/2dde6c16f03d0f0745962fcb2d769223e278ded1))

### Chores

- Update dependencies
  ([`3585471`](https://github.com/NaturalAntibody/riot_na/commit/35854716878ca0882c9dd6f7ec2044008cf85981))

### Continuous Integration

- Fix dependency-review action warning
  ([`8401f9f`](https://github.com/NaturalAntibody/riot_na/commit/8401f9f52639418113dcdd597d78b298917ca850))

- Moved dependency-review to the end of workflow to give github more time for dependency submission
  ([`9306f0e`](https://github.com/NaturalAntibody/riot_na/commit/9306f0eda2e0b02678e98767b147f4c9e5acf033))

- Upgrade GH actions
  ([`61ef9ca`](https://github.com/NaturalAntibody/riot_na/commit/61ef9cade96202f1c185b56bc1817cac9a7e8a09))


## v5.0.2 (2026-03-31)

### Bug Fixes

- Incorrect alignments for alpaca ighj-5
  ([`bece39f`](https://github.com/NaturalAntibody/riot_na/commit/bece39fb6b27f3b18b8ccc5fe13610a9f2fad107))


## v5.0.1 (2026-03-06)

### Bug Fixes

- Added missing run_on_sequence() overload - the case when optional disctiminator param is omitted
  ([`9fab2d0`](https://github.com/NaturalAntibody/riot_na/commit/9fab2d0101a40cd2bc41f0a8cb5d6cf0e483dfb3))


## v5.0.0 (2026-03-06)

### Refactoring

- Move return_all_domains from class init to run_on_sequence param
  ([`1fea7b9`](https://github.com/NaturalAntibody/riot_na/commit/1fea7b978a7cc2bdb9deacdd063a95bd16673dd0))

BREAKING CHANGE: `return_all_domains` is no longer accepted by `RiotNumberingNT.__init__`,
  `RiotNumberingAA.__init__`, `create_riot_nt`, `create_riot_aa`, `get_or_create_riot_nt`, and
  `get_or_create_riot_aa`. Pass it instead to `run_on_sequence` directly.

Before: riot = create_riot_nt(return_all_domains=True) result = riot.run_on_sequence(header, seq)

After: riot = create_riot_nt() result = riot.run_on_sequence(header, seq, return_all_domains=True)

Typed overloads added so that `Literal[True]` resolves to `list[AirrRearrangementEntry*]` and
  `Literal[False]` resolves to `AirrRearrangementEntry*`.

### Breaking Changes

- `return_all_domains` is no longer accepted by `RiotNumberingNT.__init__`,
  `RiotNumberingAA.__init__`, `create_riot_nt`, `create_riot_aa`, `get_or_create_riot_nt`, and
  `get_or_create_riot_aa`. Pass it instead to `run_on_sequence` directly.


## v4.0.7 (2025-12-19)

### Bug Fixes

- Changed allow_species parameter from list to tuple to allow hashing for caching
  ([`7daf7f4`](https://github.com/NaturalAntibody/riot_na/commit/7daf7f429880e836df58590f0b898abaef9c1d7c))

- Fixed cli and README allowed_species types
  ([`726a567`](https://github.com/NaturalAntibody/riot_na/commit/726a5672fa26077cd367e57849c63a98aa368ab1))

### Chores

- Bump dependencies with high vulnerabilities
  ([`762a20b`](https://github.com/NaturalAntibody/riot_na/commit/762a20b5d4a73435b2b1a06569d1d26c71cd57bb))

### Refactoring

- Added param signatures to get_or_create_riot_aa/nt()
  ([`de5318b`](https://github.com/NaturalAntibody/riot_na/commit/de5318b4d2838f69dee7fe3a419dadadd813a812))


## v4.0.6 (2025-11-18)

### Bug Fixes

- Aa alignments thresholds checks
  ([`87e3fbf`](https://github.com/NaturalAntibody/riot_na/commit/87e3fbf6d32a9fb9c49a26e4e7156c983da483d8))


## v4.0.5 (2025-10-31)


## v4.0.4 (2025-10-23)

### Bug Fixes

- Fine tuned alignent thersholds
  ([`012d692`](https://github.com/NaturalAntibody/riot_na/commit/012d6926d2c36b443b5bee2d14a68aa4b9e61ac0))

- Riot minimal aa alignment thresholds
  ([`b8dcd22`](https://github.com/NaturalAntibody/riot_na/commit/b8dcd2288c26748338d4de56302db3a02dbeba99))

- Segment len threshold fix
  ([`c320fd9`](https://github.com/NaturalAntibody/riot_na/commit/c320fd97ecadd7fe16ef5a19792633b49df1a2dc))


## v4.0.3 (2025-10-23)


## v4.0.2 (2025-09-24)

### Bug Fixes

- Correct scheme residue mapping for VICUGNA_PACOS
  ([`78e0893`](https://github.com/NaturalAntibody/riot_na/commit/78e0893ec4f14d7df68897d66e7dd46a29a82950))


## v4.0.1 (2025-09-22)

### Documentation

- Added readme field in pyproject.toml
  ([`6c471d2`](https://github.com/NaturalAntibody/riot_na/commit/6c471d265b79ac885590c562e2fd0f0b6d7804fa))


## v4.0.0 (2025-09-22)

### Bug Fixes

- Correct attribute name
  ([`42624ea`](https://github.com/NaturalAntibody/riot_na/commit/42624eafd58e4ebfc6c1382da96759d25aa8cb3d))

- Correct filtering using coverage and segment_length in prefiltering
  ([`70c8251`](https://github.com/NaturalAntibody/riot_na/commit/70c8251a0807bb225edb1d7bffbdd4493083ad6a))

- Riot c alignment offset fix
  ([`6a36a6d`](https://github.com/NaturalAntibody/riot_na/commit/6a36a6d491450640cf1046b90222301f0c0f1624))

### Chores

- Ipykernel dependency removed
  ([`c5292f4`](https://github.com/NaturalAntibody/riot_na/commit/c5292f4c8d949c2841866f136230bbbcd0a1daa6))

- Update build to run rust tests
  ([`ef1eb98`](https://github.com/NaturalAntibody/riot_na/commit/ef1eb987019ff66ba91d7cd2a41228df6054b707))

### Features

- Add multidomain support; user can now choose if he want to number single or many domain sequences.
  ([`7cae334`](https://github.com/NaturalAntibody/riot_na/commit/7cae334539019c9b56d7c8aead0c453e8a0a5e52))

BREAKING CHANGE: Numbering of multiple variable regions present on the same chain. New columns
  added, in airr format - segment_start and segment_end

- Added alpaca germlines database
  ([`34fa658`](https://github.com/NaturalAntibody/riot_na/commit/34fa6586b28f76d387caeb7fd6af258b7cd87ed7))

BREAKING CHANGE: Since alpaca germline database was added, the same sequence can be now assigned
  different germline genes.

### Refactoring

- Change output schema and workflow to be backward compatible without all_domains flag
  ([`f1f0652`](https://github.com/NaturalAntibody/riot_na/commit/f1f065232b20b6197d93922b8bbb9ab7d3af43f1))

- Change output schema and workflow to be backward compatible without all_domains flag
  ([`dcd3133`](https://github.com/NaturalAntibody/riot_na/commit/dcd3133d402c7c61675f45932f3ec476645fea4c))

- Cleanup
  ([`397fba2`](https://github.com/NaturalAntibody/riot_na/commit/397fba23756e8611f4a2dd4fee4ccc5870ff9406))

- Correct handling of record type for writer
  ([`4467df8`](https://github.com/NaturalAntibody/riot_na/commit/4467df872579047746dc9b165fc9299b29897ed8))

- Remove redundant code
  ([`9180a4f`](https://github.com/NaturalAntibody/riot_na/commit/9180a4f16108fc4a97ad37fd45c8ac8234ec7d53))

- Update README
  ([`b5568a7`](https://github.com/NaturalAntibody/riot_na/commit/b5568a7808b9dc940c7c4a707d6b5c3dd26fec01))

- Update README
  ([`3b542b8`](https://github.com/NaturalAntibody/riot_na/commit/3b542b85012e9c368856195c9ff1d7e81291f303))

- Update README
  ([`9fc3c72`](https://github.com/NaturalAntibody/riot_na/commit/9fc3c7204a260999c07cb5513c624845c454acb3))

### Breaking Changes

- Since alpaca germline database was added, the same sequence can be now assigned different germline
  genes.


## v3.0.0 (2025-06-24)

### Features

- C genes support for aa
  ([`dfaefab`](https://github.com/NaturalAntibody/riot_na/commit/dfaefab7a25b5a303d7a1c69bea768072a221b06))

BREAKING CHANGE: new columns related to c genes

### Refactoring

- Testing alignments for nt and aa
  ([`1acc82b`](https://github.com/NaturalAntibody/riot_na/commit/1acc82bddad55d8a6b0226f17d2d03edabd3c65f))

### Breaking Changes

- New columns related to c genes


## v2.2.2 (2025-04-07)

### Bug Fixes

- Added wheel building on linux-arm runner
  ([`541cd82`](https://github.com/NaturalAntibody/riot_na/commit/541cd8212ff052985f28a91994b80219ee7ad22f))

- Fixed workflow
  ([`a960b7b`](https://github.com/NaturalAntibody/riot_na/commit/a960b7bb3a5dc4196c73e30eb88ac172423989cd))

- Setup python3.10 on macos runner
  ([`3a3bba2`](https://github.com/NaturalAntibody/riot_na/commit/3a3bba2cfb407227b0b69b2f9a041805c93d8e59))

### Continuous Integration

- Optimize release workflow by extracting python-semantic-release to separate dependency group
  ([`a689743`](https://github.com/NaturalAntibody/riot_na/commit/a6897431604a2ae606373d9315623c938e74982b))

- Removed linux-arm test job
  ([`a240d1f`](https://github.com/NaturalAntibody/riot_na/commit/a240d1f22e273317c4a5041da068c943bfbdb6fc))


## v2.2.1 (2025-03-11)

### Bug Fixes

- Added get_or_create_riot_nt/aa() to __init__.py
  ([`5ab41ee`](https://github.com/NaturalAntibody/riot_na/commit/5ab41ee22e62dd0875a78b6478d7df984115ceb1))

### Chores

- Updated commitizen
  ([`49526aa`](https://github.com/NaturalAntibody/riot_na/commit/49526aa30559e08fa9c1f653bcaffa85bd793516))


## v2.2.0 (2025-03-11)

### Chores

- Added examplary Dockerfile
  ([`219675f`](https://github.com/NaturalAntibody/riot_na/commit/219675f5ac80917a5604f20d66e79f29b2314d54))

### Documentation

- Corrected requirements
  ([`8741c1d`](https://github.com/NaturalAntibody/riot_na/commit/8741c1dd6c96250760b99391df68e3789bc63400))

- Update README
  ([`67f47b9`](https://github.com/NaturalAntibody/riot_na/commit/67f47b9cf8767d0683c6a794e45501301c8aca2c))

### Features

- Add get_or_create_riot_nt/aa() - cached versions of create_riot_nt/aa() with support to use in
  multiprocessing pool
  ([`e7f41a2`](https://github.com/NaturalAntibody/riot_na/commit/e7f41a278d18e63d0887bfa89a8ecd76ca67d1c1))


## v2.1.1 (2025-02-17)

### Bug Fixes

- Make int_to_str_insertion() utils method public
  ([`7b3cb9a`](https://github.com/NaturalAntibody/riot_na/commit/7b3cb9a7661389c61ad898b2433c6c3f2fa77cb7))


## v2.1.0 (2025-02-11)

### Features

- Add map insertion to number function to utils
  ([`3839e92`](https://github.com/NaturalAntibody/riot_na/commit/3839e92b514dcb09e05f5440b041ab789ef06931))


## v2.0.0 (2025-02-11)

### Features

- Add e2e tests
  ([`dbfb2d2`](https://github.com/NaturalAntibody/riot_na/commit/dbfb2d296c8f1f14645a6ffed9c549bbfff27b84))

BREAKING CHANGE: change get_region() argument from Locus to ChainType

### Breaking Changes

- Change get_region() argument from Locus to ChainType


## v1.3.0 (2025-02-10)

### Build System

- Add missing maturin
  ([`445505b`](https://github.com/NaturalAntibody/riot_na/commit/445505bd1783e4b630d335e7d9388f2716f88762))

- Bump dependencies
  ([`ba5e451`](https://github.com/NaturalAntibody/riot_na/commit/ba5e45174a44d5433766a12c296f71edc43004e7))

- Migrate pyproject to poetry 2.0
  ([`8276ba6`](https://github.com/NaturalAntibody/riot_na/commit/8276ba60f4217db11efcc497486b720c84da1843))

### Features

- Add get_region() method to api
  ([`362d0b1`](https://github.com/NaturalAntibody/riot_na/commit/362d0b18ae9c758609e4c12ec4a985fb0bc3c104))


## v1.2.5 (2024-12-13)

### Continuous Integration

- Update depenendency review workflow
  ([`79f844b`](https://github.com/NaturalAntibody/riot_na/commit/79f844bce6ebea827d7e6b9ae973b8160f56f915))

### Documentation

- Add multiprocessing and Spark usage examples to README
  ([`3b0c708`](https://github.com/NaturalAntibody/riot_na/commit/3b0c70880fbef73707203192815e2e6243cce67a))


## v1.2.4 (2024-11-15)

### Bug Fixes

- Added base-ref and head-ref to dependency review action
  ([`64bfb89`](https://github.com/NaturalAntibody/riot_na/commit/64bfb89e6c2cdc06d96e9c85a69c5442511723d9))

- Importing Locus in __init__.py
  ([`4717fcd`](https://github.com/NaturalAntibody/riot_na/commit/4717fcdedd24182a40b79dd37e2178803784d6ae))

### Build System

- Bump dependencies
  ([`3f8b8e7`](https://github.com/NaturalAntibody/riot_na/commit/3f8b8e75194874f7a1c00dfc58c174e31dc298cf))

### Continuous Integration

- Add base-ref to dependency-review actions
  ([`7768fcd`](https://github.com/NaturalAntibody/riot_na/commit/7768fcda50e1661c5279ae4ae34abd880888575c))

- Added dependency review action
  ([`0007352`](https://github.com/NaturalAntibody/riot_na/commit/0007352e95dc7e549b49cc88af1ea8c9d596ea7e))


## v1.2.3 (2024-11-13)

### Bug Fixes

- Bump pyarrow version
  ([`defb606`](https://github.com/NaturalAntibody/riot_na/commit/defb6066d4867940998b6025a7e5d0680d44da69))

- Update dependencies
  ([`f724bcd`](https://github.com/NaturalAntibody/riot_na/commit/f724bcd900a659a26c9819ca2d672169c4ff4af7))

### Build System

- Pinned scikit-bio version because of danger of deprecating SSW
  ([`e3db66a`](https://github.com/NaturalAntibody/riot_na/commit/e3db66aad9d1d23a9660967b7dce1fe46b31836b))

### Refactoring

- Ignore new pylint rule
  ([`1214c86`](https://github.com/NaturalAntibody/riot_na/commit/1214c8632092627cc8f3163bba6f198cf26c9cf8))


## v1.2.2 (2024-10-24)

### Documentation

- Trigger release for docs commits
  ([`1761d9b`](https://github.com/NaturalAntibody/riot_na/commit/1761d9b11297a511ba5c90433fbf6adb6a36ec67))

### Refactoring

- Updated readme
  ([`631d630`](https://github.com/NaturalAntibody/riot_na/commit/631d630fe4ad27c6a2252f6e0e4d984f2a2b1114))


## v1.2.1 (2024-10-11)

### Bug Fixes

- Fix annotation when aa alignment failed on J gene
  ([`79d865b`](https://github.com/NaturalAntibody/riot_na/commit/79d865b601570e68e784d2f42b847fd026b942de))

### Refactoring

- Cleanup
  ([`edd5f67`](https://github.com/NaturalAntibody/riot_na/commit/edd5f6747205fbb4a66bf6db01408526b6ce52af))

- Cleanup
  ([`04bd4b8`](https://github.com/NaturalAntibody/riot_na/commit/04bd4b81a68fda7355f4e447ef5a4ebbc448de60))


## v1.2.0 (2024-10-10)

### Features

- Custom databases support
  ([`02e9dd8`](https://github.com/NaturalAntibody/riot_na/commit/02e9dd89cc64a49ed223a1e3d979f0fb9779a6ef))

- Gapped alignments
  ([`b91953a`](https://github.com/NaturalAntibody/riot_na/commit/b91953ad287d9e14b0f77461fb986a08612ee7d1))

### Refactoring

- Cleanup
  ([`572d1aa`](https://github.com/NaturalAntibody/riot_na/commit/572d1aaee93d83365ccd94bfdc1af3e511ba88a8))

- Cleanup
  ([`6cd295d`](https://github.com/NaturalAntibody/riot_na/commit/6cd295deb929c63dccfe642a50228b9ce0b883e9))


## v1.1.0 (2024-10-10)

### Features

- Added utils module with some commonly used functions
  ([`0f114b1`](https://github.com/NaturalAntibody/riot_na/commit/0f114b176b926aab7133101b0d0340abc5f42866))


## v1.0.5 (2024-09-19)

### Bug Fixes

- Unpin dependencies' fix version
  ([`8053596`](https://github.com/NaturalAntibody/riot_na/commit/8053596cacfaca9c7062b1d2180960b083ddd04c))

### Chores

- Bump scikit-bio version
  ([`058bf43`](https://github.com/NaturalAntibody/riot_na/commit/058bf436d5cb8cb2586ad1fc56a1312ca746946c))

- Regenerate poetry.lock
  ([`f280de3`](https://github.com/NaturalAntibody/riot_na/commit/f280de3dced15221c3eec21a019aa167e609da0f))

### Refactoring

- Fix linter errors
  ([`f82c6bd`](https://github.com/NaturalAntibody/riot_na/commit/f82c6bd6320c34f2c29e75071638e23b90408c16))


## v1.0.4 (2024-06-26)

### Bug Fixes

- Update README.md
  ([`8422270`](https://github.com/NaturalAntibody/riot_na/commit/84222708f7fb1c06cd74d15fb1b057d617242e2d))


## v1.0.3 (2024-06-26)

### Bug Fixes

- Update README - add links, quickstart instructions and development section
  ([`46d074e`](https://github.com/NaturalAntibody/riot_na/commit/46d074eac245ef67f3e6ce4c607b90fe94a6c907))

### Refactoring

- Added citing section
  ([`40551ee`](https://github.com/NaturalAntibody/riot_na/commit/40551eef5844eaf40587dadabaff0751441ca1e8))

- Fix workflow
  ([`a8cb445`](https://github.com/NaturalAntibody/riot_na/commit/a8cb4459f9151e98b7d203e0c94ba607d0b58feb))

- Refactored citing section
  ([`52d9c7c`](https://github.com/NaturalAntibody/riot_na/commit/52d9c7c1d6526c9458089ae27184df78867f0591))

- Stylistic change
  ([`a2f9b40`](https://github.com/NaturalAntibody/riot_na/commit/a2f9b403e3d788f368d85ac85e4f742719281798))


## v1.0.2 (2024-06-26)

### Bug Fixes

- Added short description and homepage
  ([`69985eb`](https://github.com/NaturalAntibody/riot_na/commit/69985eb3c6f26e98367636826929a725899c443b))


## v1.0.1 (2024-06-25)

### Bug Fixes

- Update README
  ([`a4d35f9`](https://github.com/NaturalAntibody/riot_na/commit/a4d35f9254c1f5edc911cd4489de326cfda5305b))


## v1.0.0 (2024-06-25)

### Features

- Init commit
  ([`8228cf2`](https://github.com/NaturalAntibody/riot_na/commit/8228cf2144a8a348c35c437121954c4797569f2d))
