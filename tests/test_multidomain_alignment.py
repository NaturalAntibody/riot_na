import pytest

from riot_na import Locus, Organism, Scheme
from riot_na.api.multidomain_riot_numbering import (
    MultidomainRiotNumberingAA,
    MultidomainRiotNumberingNT,
    create_multidomain_riot_aa,
    get_or_create_multidomain_riot_aa,
    get_or_create_multidomain_riot_nt,
)


class TestMultiDomainAlignments:
    """Test real-world multi-domain therapeutic antibody scenarios."""

    @pytest.fixture
    def human_riot_aa(self) -> MultidomainRiotNumberingAA:
        """Get amino acid numbering API."""
        return create_multidomain_riot_aa(allowed_species=(Organism.HOMO_SAPIENS,), c_domain_aligner=None)

    @pytest.fixture
    def riot_aa(self) -> MultidomainRiotNumberingAA:
        """Get amino acid numbering API."""
        return get_or_create_multidomain_riot_aa(c_domain_aligner=None)

    @pytest.fixture
    def riot_nt(self) -> MultidomainRiotNumberingNT:
        """Get nucleotide numbering API."""
        return get_or_create_multidomain_riot_nt()

    def test_devextinetug_amino_acid(self, riot_aa: MultidomainRiotNumberingAA):
        """Test Devextinetug construct (amino acid)."""
        devextinetug_sequence = (
            "EIQLQQSGPELGKPGASVKVSCRASGFSFADYYIYWVKQSHGKSLELIGYIDPFNGGDTYNQIFKGKATLTVDKSSSTAFMYLNSLTSEDSAVYYCAAFRNPSFDFWGQGTTLTVSS"
            "GGGGGGGGSGGGGGGGGG"
            "QIVLIQSPPIMSASPGEKVTLTCSASSSVSSRYLYWYQQKPGSSPKLWIYGTSNLASGVPARFSGSGSGTSFSLTISSMEAEDAASYFCHQWSSFPFTFGSGTKLEIK"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV-3GZS",
                "j_call": "IGHJ-2FQV",
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV-3GON",
                "j_call": "IGKJ-Z5J4",
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }

        results = riot_aa.run_on_sequence("devextinetug", devextinetug_sequence, scheme=Scheme.IMGT)

        assert isinstance(results, list), "Should return list of domains"
        assert len(results) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(results):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"

            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"

    def test_scfv_anti_cd19_amino_acid(self, riot_aa: MultidomainRiotNumberingAA):
        """Test scFv construct (anti-CD19) - VH-linker-VL format (amino acid)."""
        # Real anti-CD19 scFv sequence with extended domains for better recognition
        # This represents a typical CAR-T or therapeutic scFv construct
        scfv_sequence = (
            # Extended VH domain (anti-CD19) - includes more of the constant region for better identification
            "EVQLVESGGGLVKPGGSLRLSCAASGFTFSNYGMHWVRQAPGKGLEWVGWINTYTGEPTYAADFKRRFTFSLDTSKSTAYLQMNSLRAEDTAVYYCAKYYGDYLDYWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
            # (GGGGS)3 linker
            "GGGGSGGGGSGGGGS"
            # VL domain (anti-CD19)
            "EIVLTQSPGTLSLSPGERATLSCRASQRVSSSYLAWYQQKPGQAPRLLIYDASSRATGIPDRFSGSGSGTDFTLTISRLEPEDFAVYYCQQYGQSPYTFGQGTKVEIK"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV3-30*02",
                "j_call": "IGHJ4*02",
                "c_call": "IGHG1",
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV3-20*01",
                "j_call": "IGKJ2*01",
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }

        results = riot_aa.run_on_sequence("anti_CD19_scFv", scfv_sequence, scheme=Scheme.IMGT)

        # Should return multiple domains (expecting 2: VH and VL)
        assert isinstance(results, list), "Should return list of domains"
        assert len(results) == 2, "Should detect 2 domains"

        for i, domain in enumerate(results):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_scfv_anti_her2_nucleotide(self, riot_nt: MultidomainRiotNumberingNT):
        """Test scFv construct (anti-HER2) - nucleotide sequence."""
        # Real anti-HER2 scFv nucleotide sequence (trastuzumab-derived VH-linker-VL)
        scfv_nt_sequence = (
            # VH domain (nucleotide)
            "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTCCAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGCAAGGGGCTGGAGTGGGTGGCAGTTATATCATATGATGGAAGTAATAAATACTATGCAGACTCCGTGAAGGGCCGATTCACCATCTCCAGAGACAACGCCAAGAACTCACTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCTGTGTATTACTGTGCGAGAGATCGGGGGAGGAACGGTTATGATGCTTTTGATATCTGGGGCCAAGGGACAATGGTCACCGTCTCTTCAG"
            # (GGGGS)3 linker (nucleotide)
            "GGTGGCGGTTCAGGCGGAGGTGGCTCTGGCGGTGGCGGATCG"
            # VL domain (nucleotide)
            "GACATCCAGATGACCCAGTCTCCATCCTCCCTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGCCGGGCAAGTCAGGGCATTAGCAGTTGGCTGGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGTGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGTCTGCAACCTGAAGATTTTGCAACTTACTACTGTCAGCAAGCTAACAGCTTCCCTTATACGTTCGGCCAAGGGACCAAGGTGGAAATCAAACGG"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV3-30*03",
                "d_call": "IGHD3-16*02",
                "j_call": "IGHJ3*02",
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1-12*01",
                "d_call": None,
                "j_call": "IGKJ1*01",
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }

        # Test with different numbering schemes
        for scheme in [Scheme.IMGT, Scheme.CHOTHIA]:
            result = riot_nt.run_on_sequence("anti_HER2_scFv", scfv_nt_sequence, scheme=scheme)

            assert isinstance(result, list), "Should return list of domains"
            assert len(result) == 2, "Should detect 2 domains"

            for i, domain in enumerate(result):
                assert (
                    domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
                ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
                assert (
                    domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
                ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
                assert (
                    domain.d_call == expected_genes[f"domain_{i + 1}"]["d_call"]
                ), f"Expected D call {expected_genes[f'domain_{i + 1}']['d_call']}, got {domain.d_call}"
                assert (
                    domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
                ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
                assert (
                    domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
                ), f"Expected C call {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_reverse_complemented_scfv_nucleotide(self, riot_nt: MultidomainRiotNumberingNT):
        """
        Domains of a reverse complemented query are found in the reverse complemented query, as in single domain
        numbering: query_sequence is reverse complemented and segment positions refer to it.
        """
        scfv_nt_sequence = (
            "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTCCAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGCAAGGGGCTGGAGTGGGTGGCAGTTATATCATATGATGGAAGTAATAAATACTATGCAGACTCCGTGAAGGGCCGATTCACCATCTCCAGAGACAACGCCAAGAACTCACTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCTGTGTATTACTGTGCGAGAGATCGGGGGAGGAACGGTTATGATGCTTTTGATATCTGGGGCCAAGGGACAATGGTCACCGTCTCTTCAG"
            "GGTGGCGGTTCAGGCGGAGGTGGCTCTGGCGGTGGCGGATCG"
            "GACATCCAGATGACCCAGTCTCCATCCTCCCTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGCCGGGCAAGTCAGGGCATTAGCAGTTGGCTGGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGTGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGTCTGCAACCTGAAGATTTTGCAACTTACTACTGTCAGCAAGCTAACAGCTTCCCTTATACGTTCGGCCAAGGGACCAAGGTGGAAATCAAACGG"
        )
        rev_comp_sequence = scfv_nt_sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))

        forward = riot_nt.run_on_sequence("anti_HER2_scFv", scfv_nt_sequence)
        reverse = riot_nt.run_on_sequence("anti_HER2_scFv_rev_comp", rev_comp_sequence)

        assert [domain.v_call for domain in reverse] == [domain.v_call for domain in forward]
        assert [domain.j_call for domain in reverse] == [domain.j_call for domain in forward]
        for forward_domain, domain in zip(forward, reverse):
            assert forward_domain.rev_comp is False
            assert domain.rev_comp is True
            assert domain.query_sequence == scfv_nt_sequence
            assert domain.segment_start is not None
            assert domain.query_sequence[domain.segment_start - 1 : domain.segment_end] == domain.sequence
            assert (domain.segment_start, domain.segment_end) == (
                forward_domain.segment_start,
                forward_domain.segment_end,
            )

    def test_scfv_domains_are_adjacent_nucleotide(self, riot_nt: MultidomainRiotNumberingNT):
        """
        Prefiltering estimates the VL start inside the linker. The VH domain ends where the (extended) VL alignment
        starts, keeping the linker, and the VL domain starts right after it.
        """
        vh = "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTCCAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGCAAGGGGCTGGAGTGGGTGGCAGTTATATCATATGATGGAAGTAATAAATACTATGCAGACTCCGTGAAGGGCCGATTCACCATCTCCAGAGACAACGCCAAGAACTCACTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCTGTGTATTACTGTGCGAGAGATCGGGGGAGGAACGGTTATGATGCTTTTGATATCTGGGGCCAAGGGACAATGGTCACCGTCTCTTCAG"
        linker = "GGTGGCGGTTCAGGCGGAGGTGGCTCTGGCGGTGGCGGATCG"
        vl = "GACATCCAGATGACCCAGTCTCCATCCTCCCTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGCCGGGCAAGTCAGGGCATTAGCAGTTGGCTGGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGTGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGTCTGCAACCTGAAGATTTTGCAACTTACTACTGTCAGCAAGCTAACAGCTTCCCTTATACGTTCGGCCAAGGGACCAAGGTGGAAATCAAACGG"
        query = vh + linker + vl
        vl_start = len(vh) + len(linker)

        vh_domain, vl_domain = riot_nt.run_on_sequence("scFv", query)

        assert (vh_domain.v_call, vh_domain.j_call) == ("IGHV3-30*03", "IGHJ3*02")
        assert (vl_domain.v_call, vl_domain.j_call) == ("IGKV1-12*01", "IGKJ1*01")
        assert vh_domain.segment_end == vl_start
        assert vl_domain.segment_start == vl_start + 1
        assert vl_domain.v_sequence_start == 1
        assert vl_domain.sequence == query[vl_start : vl_domain.segment_end]

    def test_domains_keep_n_terminal_residues_skipped_by_alignment(self, riot_aa: MultidomainRiotNumberingAA):
        """
        Local V alignments skip the first, divergent residues of domains (e.g. IKLQQ of DIKLQQ). Domains end at the
        start of the following V alignment extended to the N-terminus, so these residues stay in their domain, and
        domains don't overlap.
        """
        blinatumomab = (
            "DIQLTQSPASLAVSLGQRATISCKASQSVDYDGDSYLNWYQQIPGQPPKLLIYDASNLVSGIPPRFSGSGSGTDFTLNIHPVEKVDAATYHCQQSTEDPWTFGGG"
            "TKLEIKGGGGSGGGGSGGGGSQVQLQQSGAELVRPGSSVKISCKASGYAFSSYWMNWVKQRPGQGLEWIGQIWPGDGDTNYNGKFKGKATLTADESSSTAYMQL"
            "SSLASEDSAVYFCARRETTTVGRYYYAMDYWGQGTTVTVSSGGGGSDIKLQQSGAELARPGASVKMSCKTSGYTFTRYTMHWVKQRPGQGLEWIGYINPSRGYTN"
            "YNQKFKDKATLTTDKSSSTAYMQLSSLTSEDSAVYYCARYYDDHYCLDYWGQGTTLTVSSVEGGSGGSGGSGGSGGVDDIQLTQSPAIMSASPGEKVTMTCRASS"
            "SVSYMNWYQQKSGTSPKRWIYDTSKVASGVPYRFSGSGSGTSYSLTISSMEAEDAATYYCQQWSSNPLTFGAGTKLELKHHHHHH"
        )

        domains = riot_aa.run_on_sequence("blinatumomab", blinatumomab)

        assert [domain.fwr1_aa for domain in domains] == [
            "DIQLTQSPASLAVSLGQRATISCKAS",
            "QVQLQQSGAELVRPGSSVKISCKAS",
            "DIKLQQSGAELARPGASVKMSCKTS",
            "DIQLTQSPAIMSASPGEKVTMTCRAS",
        ]
        # linkers stay in the preceding domains
        assert [domain.sequence_aa[-6:] for domain in domains[:-1]] == ["SGGGGS", "SGGGGS", "GSGGVD"]
        for preceding, following in zip(domains, domains[1:]):
            assert preceding.segment_end is not None
            assert following.segment_start == preceding.segment_end + 1

    def test_domains_cover_whole_query(self, riot_aa: MultidomainRiotNumberingAA, riot_nt: MultidomainRiotNumberingNT):
        """
        The first domain starts at the query start, also when prefiltering estimates it later (here the masking
        peptide and cleavable linker of vilastobart), and the last one ends at the query end: concatenated domain
        sequences give the whole query.
        """
        vilastobart = (
            "ACPGKGLPSCGGGSSGGSGVPLSLYSGGEIVLTQSPDFQSVTPKEKVTITCSANSALSYMYWYQQKPDQSPKLWVHGTSNLASGVPSRFSGSGSGTDFTLTINSL"
            "EAEDAATYYCHHWSNTQWTFGGGTKVEIKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLS"
            "KADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
        )
        blinatumomab = (
            "DIQLTQSPASLAVSLGQRATISCKASQSVDYDGDSYLNWYQQIPGQPPKLLIYDASNLVSGIPPRFSGSGSGTDFTLNIHPVEKVDAATYHCQQSTEDPWTFGGG"
            "TKLEIKGGGGSGGGGSGGGGSQVQLQQSGAELVRPGSSVKISCKASGYAFSSYWMNWVKQRPGQGLEWIGQIWPGDGDTNYNGKFKGKATLTADESSSTAYMQL"
            "SSLASEDSAVYFCARRETTTVGRYYYAMDYWGQGTTVTVSSGGGGSDIKLQQSGAELARPGASVKMSCKTSGYTFTRYTMHWVKQRPGQGLEWIGYINPSRGYTN"
            "YNQKFKDKATLTTDKSSSTAYMQLSSLTSEDSAVYYCARYYDDHYCLDYWGQGTTLTVSSVEGGSGGSGGSGGSGGVDDIQLTQSPAIMSASPGEKVTMTCRASS"
            "SVSYMNWYQQKSGTSPKRWIYDTSKVASGVPYRFSGSGSGTSYSLTISSMEAEDAATYYCQQWSSNPLTFGAGTKLELKHHHHHH"
        )

        (vilastobart_domain,) = riot_aa.run_on_sequence("vilastobart", vilastobart)
        assert vilastobart_domain.segment_start == 1
        assert vilastobart_domain.v_sequence_start_aa == 29
        assert vilastobart_domain.fwr1_aa == "EIVLTQSPDFQSVTPKEKVTITCSAN"
        assert vilastobart_domain.sequence_aa == vilastobart

        domains = riot_aa.run_on_sequence("blinatumomab", blinatumomab)
        assert len(domains) == 4
        assert "".join(domain.sequence_aa for domain in domains) == blinatumomab

        scfv = (
            "CCCAAATTTGGG"  # before the VH, prefiltering starts the first domain at 13
            "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTCCAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGC"
            "TGGGTCCGCCAGGCTCCAGGCAAGGGGCTGGAGTGGGTGGCAGTTATATCATATGATGGAAGTAATAAATACTATGCAGACTCCGTGAAGGGCCGATTCACCATC"
            "TCCAGAGACAACGCCAAGAACTCACTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCTGTGTATTACTGTGCGAGAGATCGGGGGAGGAACGGTTAT"
            "GATGCTTTTGATATCTGGGGCCAAGGGACAATGGTCACCGTCTCTTCAGGGTGGCGGTTCAGGCGGAGGTGGCTCTGGCGGTGGCGGATCGGACATCCAGATGAC"
            "CCAGTCTCCATCCTCCCTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGCCGGGCAAGTCAGGGCATTAGCAGTTGGCTGGCCTGGTATCAGCAGAAACC"
            "AGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGTGGCAGTGGATCTGGGACAGATTTCACTCTCACCAT"
            "CAGCAGTCTGCAACCTGAAGATTTTGCAACTTACTACTGTCAGCAAGCTAACAGCTTCCCTTATACGTTCGGCCAAGGGACCAAGGTGGAAATCAAACGG"
        )
        reverse_complemented_scfv = scfv[::-1].translate(str.maketrans("ACGT", "TGCA"))
        for query in (scfv, reverse_complemented_scfv):
            nt_domains = riot_nt.run_on_sequence("scFv", query)
            assert len(nt_domains) == 2
            assert nt_domains[0].segment_start == 1
            assert nt_domains[0].v_sequence_start == 14  # V alignment skips the first nucleotide of the VH
            # the query of domains on the opposite strand is reverse complemented
            assert "".join(domain.sequence for domain in nt_domains) == scfv

    def test_simple_scfv_with_constant_region(self, riot_aa: MultidomainRiotNumberingAA):
        """Test a simpler scFv with part of constant region for better recognition."""
        # Single scFv with extended constant region (more realistic for API testing)
        scfv_with_constant = (
            # VH domain with partial constant region
            "QVQLQQWGAGLLKPSETLSLTCAVFGGSFSGYYWSWIRQPPGKGLEWIGEINHRGNTNDNPSLKSRVTISVDTSKNQFALKLSSVTAADTAVYYCARERGYTYGNFDHWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
            # Linker to VL
            "GGGGSGGGGSGGGGS"
            # VL domain
            "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLT"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV4-34*01",
                "j_call": "IGHJ1*01",
                "c_call": "IGHG1",
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1D-39*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }

        results = riot_aa.run_on_sequence("scFv_with_constant", scfv_with_constant, scheme=Scheme.IMGT)

        # Should return list with at least 1 domain
        assert isinstance(results, list), "Should return list of domains"
        assert len(results) == 2, "Should detect 2 domains"
        for i, domain in enumerate(results):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_car_t_construct_with_multiple_domains(self, riot_aa: MultidomainRiotNumberingAA):
        """Test CAR-T receptor construct with multiple functional domains."""
        # Realistic CAR-T construct: scFv + hinge + transmembrane + signaling domains
        # This tests very long multi-domain constructs used in cell therapy
        car_t_sequence = (
            # scFv domain (anti-tumor antigen)
            "QVQLVQSGAEVKKPGSSVKVSCKASGGTFSSYAISWVRQAPGQGLEWMGRIIPILGIANYAQKFQGRVTITADKSTSTAYMELSSLRSEDTAVYYCAR"
            "GGGGSGGGGSGGGGS"
            "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLT"
            # CD8 hinge region
            "TTTPAPRPPTPAPTIASQPLSLRPEACRPAAGGAVHTRGLDFACD"
            # CD28 transmembrane domain
            "IYIWAPLAGTCGVLLLSLVITLYC"
            # CD28 costimulatory domain
            "KRGRKKLLYIFKQPFMRPVQTTQEEDGCSCRFPEEEEGGCEL"
            # CD3ζ signaling domain
            "RVKFSRSADAPAYQQGQNQLYNELNLGRREEYDVLDKRRGRDPEMGGKPRRKNPQEGLYNELQKDKMAEAYSEIGMKGERRRGKGHDGLYQGLSTATKDTYDALHMQALPPR"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV1-69*04",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1D-39*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }

        # Test with IMGT scheme
        result = riot_aa.run_on_sequence("CAR_T_construct", car_t_sequence, scheme=Scheme.IMGT)

        assert isinstance(result, list), "Should return list of domains"
        assert len(result) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(result):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_diabody_construct(self, riot_aa: MultidomainRiotNumberingAA):
        """Test diabody construct (VH-VL with short linker for dimerization)."""
        # Diabody format: VH1-short_linker-VL1 (forces heterodimerization)
        diabody_sequence = (
            # VH domain
            "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAK"
            # Short linker (5 amino acids - forces inter-chain pairing)
            "GGGGGGGS"
            # VL domain
            "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLT"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV3-23*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1D-39*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGK.value,
            },
        }
        result = riot_aa.run_on_sequence("diabody_construct", diabody_sequence, scheme=Scheme.IMGT)

        # Should identify as heavy chain (VH first)
        assert isinstance(result, list), "Should return list of domains"
        assert len(result) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(result):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_trispecific_antibody_construct(self, riot_aa: MultidomainRiotNumberingAA):
        """Test trispecific antibody construct with three different binding domains."""
        # Complex trispecific format: scFv1 + scFv2 + scFv3
        trispecific_sequence = (
            # First scFv (anti-target 1)
            "QVQLVQSGAEVKKPGSSVKVSCKASGGTFSSYAISWVRQAPGQGLEWMGRIIPILGIANYAQKFQGRVTITADKSTSTAYMELSSLRSEDTAVYYCAR"
            "GGGGSGGGGSGGGGS"
            "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLT"
            # Long linker
            "GGGGSGGGGSGGGGSGGGGSGGGGS"
            # Second scFv (anti-target 2)
            "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAK"
            "GGGGSGGGGSGGGGS"
            "EIVLTQSPGTLSLSPGERATLSCRASQRVSSSYLAWYQQKPGQAPRLLIYDASSRATGIPDRFSGSGSGTDFTLTISRLEPEDFAVYYCQQYGQSPYT"
            # Long linker
            "GGGGSGGGGSGGGGSGGGGSGGGGS"
            # Third scFv (anti-target 3)
            "QVQLQQWGAGLLKPSETLSLTCAVFGGSFSGYYWSWIRQPPGKGLEWIGEINHRGNTNDNPSLKSRVTISVDTSKNQFALKLSSVTAADTAVYYCAR"
            "GGGGSGGGGSGGGGS"
            "QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTLV"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV1-69*04",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1D-39*01",
                "j_call": "IGKJ4*01",
                "c_call": None,
                "locus": Locus.IGK.value,
            },
            "domain_3": {
                "v_call": "IGHV3-23*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_4": {
                "v_call": "IGKV3-20*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGK.value,
            },
            "domain_5": {
                "v_call": "IGHV4-34*01",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_6": {
                "v_call": "IGLV2-14*03",
                "j_call": None,
                "c_call": None,
                "locus": Locus.IGL.value,
            },
        }

        result = riot_aa.run_on_sequence("trispecific_Ab", trispecific_sequence, scheme=Scheme.IMGT)

        assert isinstance(result, list), "Should return list of domains"
        assert len(result) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(result):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus for domain {i + 1} {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_trastuzumab_therapeutic_antibody(self, riot_aa: MultidomainRiotNumberingAA):
        """Test a therapeutic antibody sequence (based on trastuzumab)."""
        # Realistic full-length antibody sequence (heavy chain with full constant region)
        # This represents what you'd see in actual therapeutic development
        trastuzumab_heavy = (
            # Variable region
            "EVQLVESGGGLVQPGGSLRLSCAASGFTFSNYGMHWVRQAPGKGLEWVGWINTYTGEPTYAADFKRRFTFSLDTSKSTAYLQMNSLRAEDTAVYYCAKYYGDYLDYWGQGTLVTVSS"
            # IgG1 constant region (partial for testing)
            "ASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKRVEPKSCDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSREEMTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
        )

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV3-30*02",
                "j_call": "IGHJ4*02",
                "c_call": "IGHG1",
                "locus": Locus.IGH.value,
            },
        }

        result = riot_aa.run_on_sequence("trastuzumab_heavy", trastuzumab_heavy, scheme=Scheme.IMGT)

        assert isinstance(result, list), "Should return list of domains"
        assert len(result) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(result):
            assert (
                domain.locus == expected_genes[f"domain_{i + 1}"]["locus"]
            ), f"Expected locus for domain {i + 1} {expected_genes[f'domain_{i + 1}']['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected_genes[f"domain_{i + 1}"]["v_call"]
            ), f"Expected V call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected_genes[f"domain_{i + 1}"]["j_call"]
            ), f"Expected J call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected_genes[f"domain_{i + 1}"]["c_call"]
            ), f"Expected C call for domain {i + 1} {expected_genes[f'domain_{i + 1}']['c_call']}, got {domain.c_call}"

    def test_acapatamab_therapeutic_antibody(self, riot_aa: MultidomainRiotNumberingAA):
        """Test a therapeutic antibody sequence (based on acapatamab)."""

        acapatamab_full_sequence = "QVQLVESGGGLVKPGESLRLSCAASGFTFSDYYMYWVRQAPGKCLEWVAIISDGGYYTYYSDIIKGRFTISRDNAKNSLYLQMNSLKAEDTAVYYCARGFPLLRHGAMDYWGQGTLVTVSSGGGGSGGGGSGGGGSDIQMTQSPSSLSASVGDRVTITCKASQNVDTNVAWYQQKPGQAPKSLIYSASYVYWDVPSRFSGSASGTDFTLTISSVQSEDFATYYCQQYDQQLITFGCGTKLEIKSGGGGSEVQLVESGGGLVQPGGSLKLSCAASGFTFNKYAMNWVRQAPGKGLEWVARIRSKYNNYATYYADSVKDRFTISRDDSKNTAYLQMNNLKTEDTAVYYCVRHGNFGNSYISYWAYWGQGTLVTVSSGGGGSGGGGSGGGGSQTVVTQEPSLTVSPGGTVTLTCGSSTGAVTSGNYPNWVQQKPGQAPRGLIGGTKFLAPGTPARFSGSLLGGKAALTLSGVQPEDEAEYYCVLWYSNRWVFGGGTKLTVLGGGGDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPCEEQYGSTYRCVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSREEMTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGKGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPCEEQYGSTYRCVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSREEMTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"

        expected_genes: dict[str, dict[str, str | None]] = {
            "domain_1": {
                "v_call": "IGHV-JRQS",
                "j_call": "IGHJ-EGQA",
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_2": {
                "v_call": "IGKV1-16*02",
                "j_call": "IGKJ5*01",
                "c_call": None,
                "locus": Locus.IGK.value,
            },
            "domain_3": {
                "v_call": "IGHV-GNPX",
                "j_call": "IGHJ-KZ3G",
                "c_call": None,
                "locus": Locus.IGH.value,
            },
            "domain_4": {
                "v_call": "IGLV7-43*01",
                "j_call": "IGLJ3*02",
                # scFv VL is followed by the IgG1 hinge and Fc
                "c_call": "IGHG1",
                "locus": Locus.IGL.value,
            },
        }

        result = riot_aa.run_on_sequence("acapatamab_heavy", acapatamab_full_sequence, scheme=Scheme.IMGT)

        assert isinstance(result, list), "Should return list of domains"
        assert len(result) == len(expected_genes), f"Should detect {len(expected_genes)} domains"
        for i, domain in enumerate(result):
            domain_key = f"domain_{i + 1}"
            expected = expected_genes[domain_key]
            assert (
                domain.locus == expected["locus"]
            ), f"Expected locus for {domain_key} {expected['locus']}, got {domain.locus}"
            assert (
                domain.v_call == expected["v_call"]
            ), f"Expected V call for {domain_key} {expected['v_call']}, got {domain.v_call}"
            assert (
                domain.j_call == expected["j_call"]
            ), f"Expected J call for {domain_key} {expected['j_call']}, got {domain.j_call}"
            assert (
                domain.c_call == expected["c_call"]
            ), f"Expected C call for {domain_key} {expected['c_call']}, got {domain.c_call}"

    def test_equal_score_v_alignment_reaches_germline_start(self, riot_aa: MultidomainRiotNumberingAA):
        """
        Catumaxomab VH `EVQLL…` vs mouse germline `QVQL…`: the alignment from germline position 4 (`LEQS…`, 95M) and
        the one from germline position 1 with an insertion (`EVQ-L…`, 3M1I95M) have the same score. With
        extend_alignment the V alignment reports the one reaching the germline start, so `E` belongs to the VH and is
        numbered as position 1. Without extend_alignment the shortest one (Smith-Waterman) is reported.
        """
        catumaxomab = (
            "ELVMTQSPSSLTVTAGEKVTMSCKSSQSLLNSGNQKNYLTWYQQKPGQPPKLLIYWASTRESGVPDRFTGSGSGTDFTLTISSVQAEDLAVYYCQNDYSYPLT"
            "FGAGTKLEIKGGGGSGGGGSGGGGSEVQLLEQSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSGNIHYNEKFKGKATLTADKSSST"
            "AYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSSGGGGSDIKLQQSGAELARPGASVKMSCKTSGYTFTRYTMHWVKQRPGQGLEWIGYINPSRGYTN"
            "YNQKFKDKATLTTDKSSSTAYMQLSSLTSEDSAVYYCARYYDDHYCLDYWGQGTTLTVSSHHHHHH"
        )

        vl, vh, _ = riot_aa.run_on_sequence("catumaxomab", catumaxomab, scheme=Scheme.IMGT)

        assert vl.segment_end == 128
        assert vl.sequence_aa.endswith("GGGGSGGGGSGGGGS")
        assert vh.segment_start == 129
        assert vh.v_cigar_aa is not None and vh.v_cigar_aa.startswith("3M1I")
        assert vh.v_germline_start_aa == 1
        assert vh.fwr1_aa == "EVQLLEQSGAELVRPGTSVKISCKAS"
        assert vh.scheme_residue_mapping is not None
        assert list(vh.scheme_residue_mapping.items())[:5] == [
            ("1", "E"),
            ("2", "V"),
            ("3", "Q"),
            ("3.1", "L"),
            ("4", "L"),
        ]

        _, vh_not_extended, _ = riot_aa.run_on_sequence("catumaxomab", catumaxomab, extend_alignment=False)
        assert vh_not_extended.v_cigar_aa == "95M"
        assert vh_not_extended.v_germline_start_aa == 4
