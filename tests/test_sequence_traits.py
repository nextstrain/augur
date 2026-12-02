from augur.sequence_traits import read_in_features


class TestReadInFeatures:
    def test_blank_display_name_is_treated_as_absent(self, tmp_path):
        """DISPLAY_NAME "can be blank" so a blank value must not become an empty display name."""
        features_file = tmp_path / "features.tsv"
        features_file.write_text(
            "GENE\tSITE\tALT\tDISPLAY_NAME\tFEATURE\n"
            "gyrB\t461\tN\t\tFluoroquinolones\n"
            "nuc\t1472358\tT\trrs: C513T\tStreptomycin\n",
            encoding="utf-8",
        )

        features = read_in_features(str(features_file))

        assert features["gyrB"][460]["N"] == {"feature": ["Fluoroquinolones"]}
        assert features["nuc"][1472357]["T"] == {"feature": ["Streptomycin"], "display_name": "rrs: C513T"}

    def test_literal_na_display_name_is_kept(self, tmp_path):
        features_file = tmp_path / "features.tsv"
        features_file.write_text(
            "SITE\tALT\tDISPLAY_NAME\tFEATURE\n10\tA\tNA\tFeature\n",
            encoding="utf-8",
        )

        features = read_in_features(str(features_file))

        assert features["nuc"][9]["A"]["display_name"] == "NA"
