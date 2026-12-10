from pathlib import Path
from typing import Optional, Union

from riot_na.config import GENE_DB_DIR
from riot_na.data.model import Organism, SchemeNumberingEngine
from riot_na.schemes.scheme_alignment import SchemeAligner


def create_scheme_aligner(
    scheme_numbering_engine: Union[SchemeNumberingEngine, str] = SchemeNumberingEngine.SSW,
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
) -> SchemeAligner:
    """Scheme aligner of the requested engine (``"ssw"`` or ``"profile"``); both take the germline alignments from SSW."""
    engine = SchemeNumberingEngine(scheme_numbering_engine)
    if engine == SchemeNumberingEngine.PROFILE:
        # imported here: the profile engine builds on SchemeAligner and loads numpy models lazily
        from riot_na.schemes.profile.aligner import (  # pylint: disable=import-outside-toplevel
            ProfileSchemeAligner,
        )

        return ProfileSchemeAligner(allowed_species=allowed_species, db_dir=db_dir)
    return SchemeAligner(allowed_species=allowed_species, db_dir=db_dir)
