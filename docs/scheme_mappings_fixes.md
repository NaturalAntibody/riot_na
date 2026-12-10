# Germline scheme mapping fixes (2026-12-01)

Summary of the corrections made to `riot_na/databases/scheme_mappings/<organism>/<scheme>/scheme_mapping.csv`, each in its own
commit. The mapping of a germline gene is a cigar-like string (`M` = scheme position occupied by a germline residue, `D` = scheme
position left empty, `I` = insertion) that riot merges with the query-to-germline alignment to number a query.

The non-human mappings (mouse, alpaca) were produced by aligning the germlines to human/mouse germlines with SSW and merging the
result with the best hit's mapping, without CDR smoothing. Some rows therefore contradict the rule that riot's own numbering
(`smooth_cdr_junctions`) applies, or are shifted. The checks below compare the stored mappings with IMGT's gapped germlines
(IMGT/GENE-DB: all species; IMGT alpaca IGHV pages) and with the OGRDB IMGT-gapped human and mouse sets; both are second opinions,
not oracles.

## Summary

| commit | genes | files | what changed |
|---|---|---|---|
| `e396216` | mouse IGKV-7BE5 | imgt, kabat, chothia, martin | the mapping was shifted by 2 through the whole gene (9 empty positions at the start instead of 7); the first 12 operations of each cigar were corrected |
| `0d1c666` | 79 mouse kappa germlines with a 10-residue CDR-L1 | kabat, chothia, martin | the CDR-L1 gap is moved one position left, to the insertion site (L27 Kabat; L30 Chothia, Martin) |
| `a25b388` | 11 alpaca germlines (VH2-S7/S8/S10, VH3-S8/S9/S10, VHH3-S1/S9/S10/S11/S15) | imgt, kabat, chothia, martin (20 rows) | CDR2 gaps re-laid by each scheme's rule |
| `962fb18` | mouse IGKV-3DQK | all four | the single FR1 gap moves from IMGT position 9 to 10 |
| `3af3c9e` | mouse IGKV-7BE5 | all four | the 7-residue FR1 deletion moves from positions 6-12 to 4-10 |
| `ee271f6` | (docs only) | `scheme_definitions.py` | comments: Kabat and Chothia CDR ranges differ by design |

## Details

**IGKV-7BE5 shifted by 2 (`e396216`).** Cys23 sat on position 25, Trp41 on 43 and Cys104 on 106. IGKV-7BE5 is IGKV-Z4M5 without
the 7 residues `QSIPSLT`, so the corrected cigar is that of Z4M5 in the same scheme with its residues 6-12 turned into `D`. The
placement of that 7-residue deletion was revised in `3af3c9e` (below).

**Mouse kappa CDR-L1 one residue short (`0d1c666`).** 79 genes whose CDR-L1 has 10 residues, one fewer than the 11 Kabat positions
L24-L34, left L28 (Kabat) or L31 (Chothia, Martin) empty. riot's rule puts a deletion at the insertion site and then leftwards,
which is L27 (Kabat) and L30 (Chothia, Martin), also where the Martin table marks the deleted residue "(30)". The numbering output
already followed the rule; only the stored mappings contradicted it. The cigar pattern `MMDM` around the site became `MDMM`
(79 genes x 3 schemes = 237 lines). ANARCI deletes forward from the site (L28 / L31), so these genes remain a difference of
convention with ANARCI, decided in favour of riot's rule and Martin's table.

**Alpaca CDR2 (`a25b388`).** The CDR2 gaps of 11 germlines were not where the scheme rule puts them (IMGT CDR2 gap order 61, 60,
62, 59, ...; Kabat-family H52 insertion-site layout). For VH3-S8/S9/S10 this removed a spurious H52A insertion plus H55 deletion
pair in the Kabat, Chothia and Martin mappings. All 83 alpaca IGHV alleles of IMGT agree with the corrected IMGT mappings.

**FR1 gap at 10 (`962fb18`, `3af3c9e`).** Position 10 is a standing gap of the IMGT numbering: it is empty in every IGH and IGL V
gene and is where each FR1 deletion in the mouse and human mappings sits (Lefranc et al., Dev Comp Immunol 27:55-77, 2003, Fig. 2
legend: "Position 10 in the FR1-IMGT ... are gaps compared to other V-GENE groups or subgroups"). IGKV-3DQK had it at 9, which
differed from IMGT, OGRDB, ANARCI and from riot's IGKV-YJ3U (same first 20 residues). The 7-residue FR1 deletion of IGKV-7BE5 can be
placed at 4-10, 5-11 or 6-12 because of a repeated `LT`; 4-10 is the one that ends at 10 and agrees with OGRDB (10 identical
entries) and ANARCI. IMGT gives no rule for longer FR1 deletions, so 4-10 rests on that agreement.

## Effect on riot's output

- None for the therapeutics benchmark (every domain of `data/therapeutics.csv`, four schemes, SSW and the profile HMM): the output is
  identical before and after. No therapeutic is assigned to IGKV-3DQK or IGKV-7BE5, and for the alpaca and mouse kappa CDR fixes
  `smooth_cdr_junctions` re-lays the CDR anyway.
- A sequence that is exactly one of the corrected germlines does change: IGKV-3DQK residue F was labelled 10 and is now 9 (the gap
  is at 10); IGKV-7BE5 residues L, T were labelled 4, 5 and are now 11, 12.

## Validation after the fixes

IMGT's own gapped V-REGIONs (IMGT/GENE-DB release 202649-1) match riot's IMGT mapping for 321 of 321 human, 600 of 600 mouse and
73 of 73 alpaca genes that have an identical IMGT entry. The OGRDB gapped sets match for 327 of 327 human and 1107 of 1109 mouse
genes.

## Left as they are: IGHV-MJAE and IGHV-NTLL (mouse)

The two OGRDB disagreements are not changed. riot's mapping, the profile HMM and ANARCI agree with each other and IMGT backs riot:
MJAE is identical to IMGT IGHV1-18-92\*01, which IMGT gaps at 44-45 (a real 2-residue FR2 deletion; OGRDB never gaps FR2); NTLL has no
IMGT entry, but no IMGT mouse IGHV entry gaps both 73 and 74 and its CDR2 gaps follow IMGT's order. Where OGRDB and IMGT differ,
IMGT's numbering is the reference.
