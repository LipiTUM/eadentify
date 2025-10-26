# Taking from the LipidLibrarian @add citations

import logging
import os
import urllib.request
from pathlib import Path
from typing import List, Optional, Set

import numpy as np
import pandas as pd
from pygoslin.domain.LipidFaBondType import LipidFaBondType
from pygoslin.domain.LipidLevel import LipidLevel
from pyteomics.mass import calculate_mass

from eadentify.adduct import Adduct

logger = logging.getLogger(__name__)

_ZENODO_URL="https://zenodo.org/records/17434029/files/alex123_db.h5?download=1"

class LipidQuery:
    # TODO: add config targeted search query

    DEFAULT_HDF_PATH = Path(__file__).parent / "database/alex123/alex123_db.h5"

    def __init__(self, hdf_path: Optional[str] = None, download_db: bool = False):
        self.hdf_path = hdf_path or self.DEFAULT_HDF_PATH
        logger.info("Alex123API: Loading ALEX123 database from a HDF file...")

        if not os.path.exists(self.hdf_path) and download_db:
            logger.info("Alex123API: ALEX123 database not found. Downloading ALEX123 database from Zenodo...")
            self._download_alex123_db()

        try:
            with pd.HDFStore(str(self.hdf_path), "r") as hdf5_store:
                self.alex123db = {
                    "adduct": hdf5_store["adduct"],
                    "lipid_category": hdf5_store["lipid_category"],
                    "lipid_class": hdf5_store["lipid_class"],
                    "sum_lipid_species": hdf5_store["sum_lipid_species"],
                    "molecular_lipid_species": hdf5_store["molecular_lipid_species"],
                    "fragment": hdf5_store["fragment"],
                }
            logger.info("Alex123API: Loading ALEX123 database from a HDF file done.")
        except FileNotFoundError as e:
            logger.error(
                f"Alex123API: Could not find the ALEX123 HDF5 Database. The error '{e}' occurred."
            )

    def _download_alex123_db(self):
        """Download the alex123_db.h5 file from Zenodo."""
        logger.debug(f"Downloading alex123_db.h5 from Zenodo...\nURL: {_ZENODO_URL}")
        try:
            urllib.request.urlretrieve(_ZENODO_URL, self.hdf_path)
            logger.debug(f"Download complete: {self.hdf_path}")
        except Exception as e:
            logger.info(f"Error downloading file: {e}")

    def get_database_table(self, table_name: str) -> pd.DataFrame:
        return self.alex123db[table_name]

    def parse_adducts(
        self,
        adduct_list: Optional[List[str]] = None,
    ):
        if adduct_list:
            adducts = []
            for adduct in adduct_list:
                adducts.append(Adduct(adduct))
        else:
            adducts = Adduct().get_all_adducts()
        return adducts

    def get_sum_lipid_species_by_name(self, names: Set[str]) -> pd.DataFrame:
        results = self.get_database_table("sum_lipid_species")[
            self.get_database_table("sum_lipid_species").sum_lipid_species_name.isin(
                names
            )
        ]
        results = pd.merge(
            results, self.get_database_table("lipid_class"), on="lipid_class_id"
        )
        results = pd.merge(
            results, self.get_database_table("lipid_category"), on="lipid_category_id"
        )
        return results

    def get_molecular_lipid_species_by_name(self, names: Set[str]) -> pd.DataFrame:
        results = self.get_database_table("molecular_lipid_species")[
            self.get_database_table(
                "molecular_lipid_species"
            ).molecular_lipid_species_name.isin(names)
        ]
        results = pd.merge(
            results,
            self.get_database_table("sum_lipid_species"),
            on="sum_lipid_species_id",
        )
        results = pd.merge(
            results, self.get_database_table("lipid_class"), on="lipid_class_id"
        )
        results = pd.merge(
            results, self.get_database_table("lipid_category"), on="lipid_category_id"
        )
        return results

    def get_fragment_by_molecular_lipid_species(self, ids: Set[str]) -> pd.DataFrame:
        results = self.get_database_table("fragment")[
            self.get_database_table("fragment").molecular_lipid_species_id.isin(ids)
        ]
        results = pd.merge(results, self.get_database_table("adduct"), on="adduct_id")

        return results

    def get_molecular_lipid_species_by_mz(
        self, mz: float, tolerance: float, adducts: List[str]
    ) -> pd.DataFrame:
        all_results = []
        adducts = self.parse_adducts(adducts)
        for adduct in adducts:
            neutral_mz = mz - adduct.mass
            min_mass = neutral_mz - tolerance
            max_mass = neutral_mz + tolerance

            mask = self.get_database_table(
                "sum_lipid_species"
            ).sum_lipid_species_mass.between(min_mass, max_mass)

            results = self.get_database_table("sum_lipid_species")[mask].copy()

            if results.empty:
                continue

            results["adduct"] = adduct.name

            results = pd.merge(
                results,
                self.get_database_table("lipid_class"),
                on="lipid_class_id",
            )
            results = pd.merge(
                results,
                self.get_database_table("lipid_category"),
                on="lipid_category_id",
            )

            mask = results.lipid_class_name.isin(adduct.classes_per_adduct)
            results = results[mask]

            results = pd.merge(
                results,
                self.get_database_table("molecular_lipid_species"),
                on="sum_lipid_species_id",
            )

            all_results.append(results)
        if all_results:
            final_results = pd.concat(all_results, ignore_index=True)
            return final_results
        else:
            return pd.DataFrame()

    def get_sum_lipid_species_by_mz(
        self, mz: float, tolerance: float, adducts: List[Adduct]
    ) -> pd.DataFrame:
        all_results = []
        adducts = self.parse_adducts(adducts)
        for adduct in adducts:
            neutral_mz = mz - adduct.mass
            min_mass = neutral_mz - tolerance
            max_mass = neutral_mz + tolerance

            mask = self.get_database_table(
                "sum_lipid_species"
            ).sum_lipid_species_mass.between(min_mass, max_mass)

            results = self.get_database_table("sum_lipid_species")[mask].copy()

            if results.empty:
                continue

            results["adduct"] = adduct.name

            results = pd.merge(
                results,
                self.get_database_table("lipid_class"),
                on="lipid_class_id",
            )
            results = pd.merge(
                results,
                self.get_database_table("lipid_category"),
                on="lipid_category_id",
            )

            mask = results.lipid_class_name.isin(adduct.classes_per_adduct)
            results = results[mask]

            all_results.append(results)

        if all_results:
            final_results = pd.concat(all_results, ignore_index=True)
            return final_results
        else:
            return pd.DataFrame()

    def get_fragment_by_mz(
        self, mz: float, tolerance: float, adducts: List[Adduct]
    ) -> pd.DataFrame:
        results_adducts = self.get_database_table("adduct")[
            self.get_database_table("adduct").adduct_name.isin(
                [adduct.name for adduct in adducts]
            )
        ]
        results = self.get_database_table("fragment")[
            self.get_database_table("fragment").adduct_id.isin(
                results_adducts.adduct_id
            )
            & self.get_database_table("fragment").fragment_mass.between(
                mz - tolerance, mz + tolerance
            )
        ]
        return results


class EAD_Query:
    DEFAULT_HDF_PATH = Path(__file__).parent / "database/ead_database/dataset.h5"
    DELTA_FIRST_BLOOD = calculate_mass(formula="CH3")
    DELTA_SINGLE_BOND = calculate_mass(formula="CH2")
    DELTA_DOUBLE_BOND = calculate_mass(formula="C")

    def __init__(self, lipid_query: LipidQuery, hdf_path: Optional[str] = None):
        """
        Initialize the EAD_Query object.

        Args:
            lipid_query (LipidQuery): An instance of the LipidQuery class.
            hdf_path (Optional[str]): Path to the HDF5 database file.
                                      Defaults to the default library path.
        """
        self.lipid_query = lipid_query  # Save the LipidQuery instance
        self.hdf_path = hdf_path or self.DEFAULT_HDF_PATH
        logger.info("EAD fragments: Loading EAD Lipidomics database from a HDF file...")

        try:
            with pd.HDFStore(str(self.hdf_path), "r") as hdf5_store:
                self.ead_fragments = {
                    "headgroups": hdf5_store["headgroups"],
                    "sn_diagnostics": hdf5_store["sn_diagnostics"],
                    "db_diagnostics": hdf5_store["db_diagnostics"],
                    "lipidmaps": hdf5_store["lipidmaps"],
                }
            logger.info(
                "EAD fragments: Loading EAD Lipidomics database from a HDF file done."
            )
        except FileNotFoundError as e:
            logger.error(
                f"EAD fragments: Could not find the EAD Lipidomics HDF5 Database. The error '{e}' occurred."
            )

    def get_database_table(self, table_name: str) -> pd.DataFrame:
        return self.ead_fragments[table_name]

    def accio_hg_fragments(self, mz: float, lipid_class: str, adduct: str):
        mask1 = self.ead_fragments["headgroups"]["lipid_class_name"] == lipid_class
        mask2 = self.ead_fragments["headgroups"]["adduct"] == adduct

        result = self.ead_fragments["headgroups"][mask1 & mask2].copy()

        if result.empty:
            return np.array([])

        fragments = np.array(result.headgroup_fragments.iloc[0].split(","))
        fragments = fragments.astype(np.float64)

        ion_masses = self.compute_ion_masses(mz, fragments)

        return ion_masses

    def compute_ion_masses(self, mz: float, fragments: np.ndarray):
        # Add mz to non-positive values in fragments
        fragments[fragments <= 0.0] += mz

        return fragments

    def molspecies_query(
        self,
        sum_lipid_species_name,
    ):
        mask = self.ead_fragments["lipidmaps"]["SumSpecies"] == sum_lipid_species_name
        matched_lipids = self.ead_fragments["lipidmaps"][mask].reset_index().copy()

        return matched_lipids

    def accio_sn_fragments(
        self, mz: float, molecular_species, lipid_category_name, adduct
    ):
        # if molecular_species is None
        if not molecular_species:
            return np.array([])

        # EAD logic
        mask_category = (
            self.ead_fragments["sn_diagnostics"]["lipid_category_name"]
            == lipid_category_name
        )
        fragment_df = self.ead_fragments["sn_diagnostics"][mask_category].copy()
        fa_list = molecular_species.lipid.fa_list

        sn_fragments = []
        for fa in fa_list:
            fa_name = fa.to_string(LipidLevel.SN_POSITION)
            if fa_name == "0:0":
                continue
            mask_sn = fragment_df["fatty_acid"] == fa_name
            result = fragment_df[mask_sn].copy()

            if result.empty:
                break
            fragments = np.array(result.sn_fragments.iloc[0].split(","))
            fragments = fragments.astype(np.float64)
            fragments[fragments <= 0.0] += mz
            sn_fragments.append(fragments)

        # CID logic
        ether_bond = any(
            fa.lipid_FA_bond_type
            in [LipidFaBondType.ETHER_PLASMENYL, LipidFaBondType.ETHER_PLASMANYL]
            for fa in molecular_species.lipid.fa_list
        )
        if ether_bond:
            molecular_species_name = (
                molecular_species.lipid.build_lipid_subspecies_name(
                    LipidLevel.SN_POSITION
                )
            )
        else:
            molecular_species_name = (
                molecular_species.lipid.build_lipid_subspecies_name(
                    LipidLevel.SN_POSITION
                )
            )

            lipid_class = molecular_species.get_extended_class()
            fa_list_sorted = sorted(
                [fa.to_string(LipidLevel.SN_POSITION) for fa in fa_list]
            )

            molecular_species_name = f"{lipid_class} {'-'.join(fa_list_sorted)}"

        ids = self.lipid_query.get_molecular_lipid_species_by_name(
            [molecular_species_name]
        )["molecular_lipid_species_id"].to_list()

        if not ids:
            return np.array([])

        cid_fragments = self.lipid_query.get_fragment_by_molecular_lipid_species(ids)
        cid_fragments = cid_fragments[cid_fragments["adduct_name"] == adduct]
        cid_fragment_masses = cid_fragments.fragment_mass.to_numpy()

        # Combine SN and CID fragments
        sn_fragments = np.concatenate(sn_fragments) if sn_fragments else np.array([])
        all_fragments = np.concatenate([sn_fragments[1:], cid_fragment_masses])

        all_fragments.sort()

        merged = []
        current_group = [all_fragments[0]]

        for i in range(1, len(all_fragments)):
            if all_fragments[i] - current_group[-1] <= 0.01:
                current_group.append(all_fragments[i])
            else:
                merged.append(sum(current_group) / len(current_group))
                current_group = [all_fragments[i]]

        # Add the last group
        merged.append(sum(current_group) / len(current_group))
        merged = np.concatenate([[sn_fragments[0]], merged])

        return np.round(merged, 4)

    def accio_db_fragments(
        self, mz: float, lipid_class_name, molecular_species, adduct, db_check
    ):
        if not db_check:
            return np.array([])

        mask1 = (
            self.ead_fragments["db_diagnostics"]["lipid_class_name"] == lipid_class_name
        )
        mask2 = self.ead_fragments["db_diagnostics"]["adduct"] == adduct
        db_info = self.ead_fragments["db_diagnostics"][mask1 & mask2]
        if db_info.empty:
            return np.array([])
        db_origin_str = db_info.iloc[0].get("db_origin", "")
        if not db_origin_str or not isinstance(db_origin_str, str):
            return np.array([mz])

        db_origin = np.array(db_origin_str.split(",")).astype(np.float64)

        fa_list = molecular_species.lipid.fa_list
        db_peaks = []
        for origin in db_origin:
            for fa in fa_list:
                if fa.num_carbon == 0:
                    continue
                peaks = np.zeros(fa.num_carbon)
                peaks[1:-1] = -self.DELTA_SINGLE_BOND
                peaks[-1] = -self.DELTA_FIRST_BLOOD
                if isinstance(fa.double_bonds, dict):
                    db_pos = list(fa.double_bonds.keys())
                    peaks[list(db_pos)] = -self.DELTA_DOUBLE_BOND
                    peaks = np.cumsum(peaks[::-1])[::-1]
                    int_indices = np.array(list(db_pos), dtype=int)
                    peaks = np.delete(peaks, int_indices)
                elif fa.double_bonds == 0:
                    peaks = np.cumsum(peaks[::-1])[::-1]
                else:
                    peaks = np.array([])

                peaks = np.concatenate([peaks, peaks - calculate_mass("H1")])
                db_peaks.append(mz + origin + peaks)

        db_peaks = np.unique(np.concatenate(db_peaks))

        return np.round(db_peaks, 4)

    def accio_precursor_peaks(self, mz: float, lipid_class_name, adduct):
        mask1 = (
            self.ead_fragments["db_diagnostics"]["lipid_class_name"] == lipid_class_name
        )
        mask2 = self.ead_fragments["db_diagnostics"]["adduct"] == adduct
        db_info = self.ead_fragments["db_diagnostics"][mask1 & mask2]

        if db_info.empty:
            return np.array([mz])

        db_origin_str = db_info.iloc[0].get("db_origin", "")
        if not db_origin_str or not isinstance(db_origin_str, str):
            return np.array([mz])

        db_origin = np.array(db_origin_str.split(",")).astype(np.float64)

        return np.round(db_origin + mz, 4)
