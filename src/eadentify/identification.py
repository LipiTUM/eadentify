import logging
from typing import List

import numpy as np
import pandas as pd
from pygoslin.domain.LipidLevel import LipidLevel
from pygoslin.parser.Parser import LipidParser

from eadentify import scoring, utils
from eadentify.lipid_query import EAD_Query, LipidQuery
from eadentify.spectrum import Spectrum

logger = logging.getLogger(__name__)


class Identification:

    def __init__(self, lipid_parser=None):

        self.lipid_query = LipidQuery()
        self.ead_query = EAD_Query(self.lipid_query)
        if lipid_parser is None:
            self.lipid_parser = LipidParser()
        else:
            self.lipid_parser = lipid_parser

    def filter_intensity_by_percentile(self, peaks, intensity, percentile):
        """Filter peaks and intensities by percentile threshold."""
        sort_order = np.argsort(intensity)
        sorted_intensity = intensity[sort_order][::-1]
        sorted_peaks = peaks[sort_order][::-1]
        threshold = np.percentile(sorted_intensity, percentile)
        mask = sorted_intensity > threshold

        # logger.debug("Filtered intensities above percentile threshold: %s", threshold)

        return sorted_peaks[mask], sorted_intensity[mask]

    def filter_head_group_matches(
        self,
        sum_matches,
        precursor_mz,
        peaks,
        intensity,
        tolerance_unit,
        hg_tolerance,
        percentage_headgroups,
    ):
        """Filter sum matches based on head group fragments."""
        head_group_check = []
        sum_lipid_species_name_list = []

        sum_matches = sum_matches[
            sum_matches["lipid_category_name"] == "Glycerophospholipid"
        ].copy()

        if sum_matches.empty:
            return pd.DataFrame([])

        for _, matchlipid in sum_matches.iterrows():
            lipid_class_name = matchlipid["lipid_class_name"]
            adduct = matchlipid["adduct"]

            try:
                lipid = self.lipid_parser.parse(matchlipid["sum_lipid_species_name"])
            except:
                sum_lipid_species_name_list.append("None")
                head_group_check.append(False)
                continue

            sum_lipid_species_name_list.append(lipid.get_lipid_string())

            head_group_fragments = self.ead_query.accio_hg_fragments(
                precursor_mz, lipid_class_name, adduct
            )

            if head_group_fragments.size == 0:
                head_group_check.append(False)
                continue

            if tolerance_unit == "ppm":
                hg_tolerance = utils.ppm_to_mz(
                    np.abs(head_group_fragments), hg_tolerance
                )

            _, peak_val, _ = scoring.match_check(
                peaks, head_group_fragments, intensity, tolerance=hg_tolerance
            )

            head_group_check.append(
                len(peak_val) >= len(head_group_fragments) * percentage_headgroups
            )

        sum_matches["sum_lipid_species_name"] = sum_lipid_species_name_list
        sum_matches["head_group_check"] = head_group_check
        return sum_matches[sum_matches["head_group_check"]]

    def sn_group_check(self, sum_matches, precursor_mz, rt):
        """Perform SN group check on matches."""
        mol_species_list = []

        for _, sum_lipid_species in sum_matches.iterrows():
            molecular_species = self.ead_query.molspecies_query(
                sum_lipid_species.get("sum_lipid_species_name"),
            )

            if molecular_species.empty:
                mol_species_list.append(
                    pd.DataFrame(
                        [
                            [
                                0,
                                sum_lipid_species.get("sum_lipid_species_name"),
                                None,
                                sum_lipid_species.get("sum_lipid_species_name"),
                                sum_lipid_species.get("adduct"),
                                sum_lipid_species.get("lipid_class_name"),
                                sum_lipid_species.get("lipid_category_name"),
                            ]
                        ],
                        columns=[
                            "index",
                            "SumSpecies",
                            "MolecularSpecies",
                            "sum_lipid_species_name",
                            "adduct",
                            "lipid_class_name",
                            "lipid_category_name",
                        ],
                    )
                )
                continue

            molecular_species["sum_lipid_species_name"] = sum_lipid_species[
                "sum_lipid_species_name"
            ]
            molecular_species["adduct"] = sum_lipid_species["adduct"]
            molecular_species["lipid_class_name"] = sum_lipid_species[
                "lipid_class_name"
            ]
            molecular_species["lipid_category_name"] = sum_lipid_species[
                "lipid_category_name"
            ]
            mol_species_list.append(molecular_species)

        if not mol_species_list:
            return pd.DataFrame([])

        molecular_species = pd.concat(mol_species_list)
        molecular_species["mz"] = precursor_mz
        molecular_species["rt"] = rt

        return molecular_species

    def identification_pipeline(
        self,
        spectrum: Spectrum,
        tolerance: float = 0.01,
        tolerance_unit: str = "mz",
        hg_tolerance: float = 0.025,
        percentage_headgroups: float = 0.5,
        sn_tolerance: float = 0.025,
        db_tolerance: float = 0.025,
        percentile=95,
        show_top: int = 3,
        adducts: List[str] = None,
    ) -> List:

        precursor_mz = spectrum.precursor
        peaks = spectrum.mz
        intensity = spectrum.intensity
        rt = spectrum.scan_time

        # logger.debug("Precursor m/z and rt: %s %s", precursor_mz, rt)

        if tolerance_unit == "ppm":
            mz_tolerance = utils.ppm_to_mz(precursor_mz, tolerance)
        else:
            mz_tolerance = tolerance

        sum_matches = self.lipid_query.get_sum_lipid_species_by_mz(
            precursor_mz,
            mz_tolerance,
            adducts,
        )

        # logger.debug("Sum matches shape: %s", sum_matches.shape)
        # logger.debug("Sum matches (head):\n%s", sum_matches.head())

        if sum_matches.empty:
            return pd.DataFrame([])

        percentile_peaks, percentile_intensity = self.filter_intensity_by_percentile(
            peaks, intensity, percentile
        )

        # * Head Group Check
        sum_matches = self.filter_head_group_matches(
            sum_matches,
            precursor_mz,
            percentile_peaks,
            percentile_intensity,
            tolerance_unit,
            hg_tolerance,
            percentage_headgroups,
        )

        # logger.debug("HG filter shape: %s", sum_matches.shape)
        # logger.debug("HG filter (head):\n%s", sum_matches.head())

        if sum_matches.empty:
            return pd.DataFrame([])

        # * SN Group Check
        molecular_species = self.sn_group_check(sum_matches, precursor_mz, rt)

        # logger.debug("SN Group Check shape: %s", molecular_species.shape)
        # logger.debug("SN Group Check (head):\n%s", molecular_species.head())

        # * SN Scoring
        molecular_species["MolecularSpecies"] = molecular_species[
            "MolecularSpecies"
        ].apply(
            lambda x: (
                self.lipid_parser.parse(x).get_lipid_string(
                    LipidLevel.STRUCTURE_DEFINED
                )
                if x
                else None
            )
        )

        # logger.debug(
        #     "molecular_species shape after goslin parse: %s", molecular_species.shape
        # )
        # logger.debug(
        #     "molecular_species shape after goslin parse:\n%s", molecular_species.head()
        # )

        molecular_species.drop_duplicates(
            subset="MolecularSpecies",
            inplace=True,
        )

        molecular_species["sn_ref"] = molecular_species.apply(
            lambda x: (
                self.ead_query.accio_sn_fragments(
                    precursor_mz,
                    self.lipid_parser.parse(x.MolecularSpecies),
                    x["lipid_category_name"],
                    x.adduct,
                )
                if x.MolecularSpecies
                else np.array([])
            ),
            axis=1,
        )

        # logger.debug(
        #     "molecular_species shape after sn_ref: %s", molecular_species.shape
        # )
        # logger.debug(
        #     "molecular_species shape after sn_ref:\n%s", molecular_species.head()
        # )

        mask = molecular_species["sn_ref"].apply(len) > 0
        if molecular_species[mask].empty:
            return molecular_species.reset_index(drop=True)

        molecular_species = molecular_species[mask]
        min_max_sn = molecular_species["sn_ref"].explode().agg(["min", "max"])

        # Get the window for sn scoring
        mask = (peaks > min_max_sn.iloc[0] - 5) & (peaks < min_max_sn.iloc[1] + 5)
        sn_windows_peaks = peaks[mask]
        sn_windows_intensity = intensity[mask]
        # sum_window_intensity = sn_windows_intensity.sum()
        sum_window_intensity = np.sort(sn_windows_intensity)[-10:].sum()

        # logger.debug("sum_window_intensity min_max_sn: %s", min_max_sn.shape)
        # logger.debug("sum_window_intensity:\n%s", sum_window_intensity)

        if sn_windows_intensity.size == 0:
            molecular_species["sn_score"] = 0
            molecular_species.drop_duplicates(
                subset="sum_lipid_species_name", inplace=True
            )
            return molecular_species.reset_index(drop=True)

        molecular_species["sn_score"] = molecular_species["sn_ref"].apply(
            lambda x: scoring.sn_score(
                sn_windows_peaks,
                sn_windows_intensity,
                sn_tolerance,
                x,
                sum_window_intensity,
            )
        )

        # logger.debug("molecular_species sn_score: %s", molecular_species.shape)
        # logger.debug("molecular_species sn_score:\n%s", molecular_species.head())

        molecular_species.reset_index(drop=True, inplace=True)
        mask = molecular_species["sn_score"] > 0

        if molecular_species[mask].empty:
            molecular_species.drop_duplicates(
                subset="sum_lipid_species_name", inplace=True
            )
            return molecular_species.reset_index(drop=True)

        # logger.debug("molecular_species sn_score > 0: %s", molecular_species.shape)
        # logger.debug("molecular_species sn_score > 0:\n%s", molecular_species.head())

        lipid_molecular_species = molecular_species[mask].copy()
        lipid_molecular_species["structure_defined"] = lipid_molecular_species[
            "MolecularSpecies"
        ].apply(lambda x: utils.parse_structure_defined(self.lipid_parser.parse(x)))

        lipid_molecular_species["subset_count"] = lipid_molecular_species.groupby(
            ["sn_score", "structure_defined"]
        )["sn_score"].transform("count")

        lipid_molecular_species = lipid_molecular_species.drop_duplicates(
            subset=["sn_score", "structure_defined"]
        ).reset_index(drop=True)

        # * DB Scoring
        lipid_molecular_species["db_check"] = lipid_molecular_species.apply(
            lambda x: self.lipid_parser.parse(
                x["sum_lipid_species_name"]
            ).lipid.info.db_num()
            > 0,
            axis=1,
        )

        lipid_molecular_species["precursor_peaks"] = lipid_molecular_species.apply(
            lambda x: self.ead_query.accio_precursor_peaks(
                precursor_mz, x["lipid_class_name"], x["adduct"]
            ),
            axis=1,
        )

        # logger.debug(
        #     "lipid_molecular_species db_check: %s", lipid_molecular_species.shape
        # )
        # logger.debug(
        #     "lipid_molecular_species db_check:\n%s", lipid_molecular_species.head()
        # )

        lipid_molecular_species["db_ref"] = lipid_molecular_species.apply(
            lambda row: self.ead_query.accio_db_fragments(
                precursor_mz,
                row["lipid_class_name"],
                self.lipid_parser.parse(row["MolecularSpecies"]),
                row["adduct"],
                row["db_check"],
            ),
            axis=1,
        )

        lipid_molecular_species[["total_db_score", "db_score"]] = (
            lipid_molecular_species.apply(
                lambda row: scoring.db_score(
                    precursor_mz,
                    peaks,
                    intensity,
                    self.lipid_parser.parse(row["MolecularSpecies"]),
                    row["db_ref"],
                    row["db_check"],
                    row["precursor_peaks"],
                    db_tolerance,
                ),
                axis=1,
                result_type="expand",
            )
        )
        # logger.debug(
        #     "lipid_molecular_species db_score: %s", lipid_molecular_species.shape
        # )
        # logger.debug(
        #     "lipid_molecular_species db_score:\n%s", lipid_molecular_species.head()
        # )

        lipid_molecular_species_topn = lipid_molecular_species.sort_values(
            by=["sn_score", "total_db_score"],
            ascending=[False, False],
        )[:show_top].reset_index()

        # logger.debug("Scoring is done\n")
        return lipid_molecular_species_topn
