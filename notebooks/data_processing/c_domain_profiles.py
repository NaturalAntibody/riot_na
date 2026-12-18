"""Rebuild the numbered rows of the C domain profile HMMs (riot_na/databases/imgt_db/c_domain_profile_rows.tsv).

Reference rows are the IMGT numbered human C germlines (whole gene scheme mappings), expanded with the IMGT C domain
targets of all species that the model numbers with the conserved cysteines (IMGT 23 and 104) in place.
Run after rebuilding c_domains.tsv: ``poetry run python -m notebooks.data_processing.c_domain_profiles``
"""

from riot_na.schemes.profile.c_domain_model import build_rows_file

if __name__ == "__main__":
    print(build_rows_file())
