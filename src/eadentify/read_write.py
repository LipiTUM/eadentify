import logging
import re
from pathlib import Path
from typing import List

import h5py
import numpy as np
import pandas as pd
import pyopenms as oms
import pyteomics.mgf as py_mgf
from pygoslin.domain.LipidLevel import LipidLevel

from eadentify.spectrum import Spectrum

logger = logging.getLogger(__name__)


class IO_eadentify:
    def __init__(self):
        """
        Initializes the IO_eadentify class.
        This class provides methods to read and write mass spectrometry data
        in various formats such as mzML and MGF.
        """
        pass

    @staticmethod
    def readMZML(file: str, returnMS2only: bool = True) -> pd.DataFrame:
        """
        Reads in a mzML file and returns a pandas DataFrame containing the
        precursor m/z, retention time, m/z array and intensity array.

        Args:
            file (str): The path to the mzML file.
            returnMS2only (bool): Whether to only return MS2 spectra. Defaults to True.

        Returns:
            pd.DataFrame: A DataFrame containing the precursor m/z, retention time,
                m/z array and intensity array.
        """
        experiment = oms.MSExperiment()
        oms.MzMLFile().load(file, experiment)

        if returnMS2only:
            spectra = experiment.getSpectra()
            experiment = oms.MSExperiment()
            for spec in spectra:
                if spec.getMSLevel() == 2:
                    experiment.addSpectrum(spec)
            df = experiment.get_df()
            df["PrecursorMz"] = [
                experiment.getSpectrum(idx).getPrecursors()[0].getMZ()
                for idx in df.index
            ]
            df = df[["PrecursorMz", "RT", "mzarray", "intarray"]]
        else:
            df = experiment.get_df()
        del experiment
        
        return df
    
    @staticmethod
    def parse_mgf(file_content: str) -> List[dict]:
        """
        Parse a MGF file content and return a list of dictionaries containing
        the metadata and peak information for each spectrum.

        Args:
            file_content (str): The MGF file content.

        Returns:
            List[dict]: A list of dictionaries containing the metadata and peak
                information for each spectrum.
        """
        entries = []
        lines = file_content.strip().split("\n")
        metadata = {}
        mz_values = []
        intensity_values = []
        peaks_started = False

        # Iterate through the lines of the MGF file
        for line in lines:
            line = line.strip()

            if not line:
                continue

            # Check for the start of a new spectrum
            if line.startswith("BEGIN IONS"):
                metadata = {}
                mz_values = []
                intensity_values = []
                peaks_started = False

            # Check for the end of a spectrum
            elif line.startswith("END IONS"):
                entries.append(
                    {
                        "metadata": metadata,
                        "m/z array": np.array(mz_values),
                        "intensity array": np.array(intensity_values),
                    }
                )

            # Parse the metadata of a spectrum
            elif "=" in line and not peaks_started:
                key, value = line.split("=", 1)
                metadata[str.lower(key.strip())] = value.strip()

            # Parse the peaks of a spectrum
            else:
                parts = re.split(r"\s+", line)
                if len(parts) == 2:
                    mz_values.append(float(parts[0]))
                    intensity_values.append(float(parts[1]))

        return entries
    
    @staticmethod
    def readMGF(
        file: str,
    ) -> pd.DataFrame:
        """
        Reads in an MGF file and returns a pandas DataFrame containing
        the MS2 spectra.

        The DataFrame contains the following columns:
            - PrecursorMz: The m/z of the precursor ion.
            - RT: The retention time of the precursor ion.
            - mzarray: The m/z values of the peaks in the spectrum.
            - intarray: The intensity values of the peaks in the spectrum.

        Args:
            file (str): The path to the MGF file.
        """
        # TODO: mzmine feature ID group by and merge ms2 spectra
        df = pd.DataFrame(columns=["PrecursorMz", "RT", "mzarray", "intarray"])
        fixed_file = Path(file)
        # Replace : with = and , with . in the file
        fixed_file.write_text(
            fixed_file.read_text().replace(":", "=").replace(",", ".")
        )
        mgf_file = IO_eadentify.parse_mgf(fixed_file.read_text())
        scan_idx = 1
        for spec in mgf_file:
            if int(spec["metadata"].get("num peaks")) > 5:
                # Get the m/z and intensity values
                mz = spec["m/z array"].reshape(-1)
                intensity = spec["intensity array"].reshape(-1)
                # Handle RT conversion
                rt_seconds = spec["metadata"].get("rtinseconds")
                rt_minutes = spec["metadata"].get("rtinminutes")

                if rt_seconds is not None:
                    rt = float(rt_seconds) / 60.0  # Convert seconds to minutes
                elif rt_minutes is not None:
                    rt = float(rt_minutes)
                else:
                    rt = None
                precursor = float(spec["metadata"].get("pepmass"))
                df.loc[scan_idx] = [precursor, rt, mz, intensity]
                scan_idx += 1

        return df
    
    @staticmethod
    def readOpenMSExp(df):
        """
        Reads in a pandas DataFrame containing OpenMS MS2 spectra
        and returns a list of Spectrum objects.

        Args:
            df (pd.DataFrame): A DataFrame containing the MS2 spectra.
                The DataFrame must contain the following columns:
                    - PrecursorMz (float): The precursor m/z.
                    - RT (float): The retention time.
                    - mzarray (numpy array): The m/z array.
                    - intarray (numpy array): The intensity array.

        Returns:
            list: A list of Spectrum objects.
        """
        SpectrumList = []
        for idx, spec in df.iterrows():
            # Extract the spectrum data
            spectrum_data = {
                # The level of the spectrum (MS/MS)
                "level": 2,
                # The name of the spectrum
                "name": f"{spec.PrecursorMz}_{spec.RT}",
                # The intensity array
                "intensity": spec.intarray,
                # The m/z array
                "mz": spec.mzarray,
                # The total ion count
                "tic": spec.intarray.sum(),
                # The scan index
                "scan_index": idx,
                # The precursor m/z
                "precursor": spec.PrecursorMz,
                # The scan time (retention time)
                "scan_time": spec.RT,
            }
            # Create a Spectrum object
            SpectrumList.append(Spectrum(**spectrum_data))
        # Return the list of Spectrum objects
        return SpectrumList

    @staticmethod
    def read_hdf5_group(group: h5py.Group):
        return [Spectrum.from_hdf5(hdf5_dataset=dataset) for dataset in group.values()]

    def format_lists(data):
        cols = [[], [], []]
        for sublist in data:
            if not sublist:
                for col in cols:
                    col.append("")
            else:
                for i in range(3):
                    cols[i].append(",".join(str(item[i]) for item in sublist))

        return ["/".join(col) for col in cols]

    @staticmethod
    def write_identifications(
        candidates,
        lipid_parser,
        name: str = "result",
        prefix: str = "_identification",
        output_folder: str = "./",
    ) -> None:
        """
        Writes the identifications to a tsv file.

        Args:
            candidates (list): A list of DataFrames each containing the
                identifications for a sample.
            lipid_parser (LipidParser): The LipidParser object used to parse
                the lipid strings.
            name (str): The name of the output file.
            prefix (str): The prefix of the output file.
            output_folder (str): The output folder.

        """
        adduct_mapping = {"+H+": "[M+H]+", "+Na+": "[M+Na]+", "+NH4+": "[M+NH4]+"}

        scan_idx = 2

        with open(f"{output_folder}/{name}{prefix}.tsv", "w") as f:
            # Write the header
            header = (
                "m/z\tRT\tLipid Species\tAdduct\tMolecular Species\t"
                "Sn Score\tTotal Double Bond Score\tDouble Bond Position\t"
                "Double Bond Score\tDouble Bond Angle\tRank\tLipid Class\tMSMS Scan Idx\n"
            )
            f.write(header)

            # Write the identifications
            for lipid_candidates in candidates:
                for idx, lipid in lipid_candidates.iterrows():
                    idx += 1
                    mz = lipid["mz"]
                    rt = lipid["rt"]
                    sum_species = lipid["SumSpecies"]
                    adduct = str(lipid["adduct"])
                    adduct = adduct_mapping[adduct]
                    lipid_class = lipid["lipid_class_name"]

                    if getattr(lipid, "sn_score", None) == 0 or not hasattr(
                        lipid, "sn_score"
                    ):
                        # TODO: if it is only one chain write also in the molecular species
                        f.write(
                            f"{mz}\t{rt}\t{sum_species}\t{adduct}\t{sum_species}\t\t\t\t\t\t{idx}\t{lipid_class}\t{scan_idx}\n"
                        )
                    else:
                        if lipid["subset_count"] > 1:
                            molecular_species = lipid["structure_defined"]
                        else:
                            molecular_species = lipid["MolecularSpecies"]

                        sn_score = lipid["sn_score"]
                        total_db_score = lipid["total_db_score"]

                        if total_db_score == 0:
                            total_db_score = ""
                            lipid_parsed = lipid_parser.parse(molecular_species)
                            if (
                                lipid_parsed.lipid.info.level
                                == LipidLevel.MOLECULAR_SPECIES
                            ):
                                molecular_species = lipid_parsed.get_lipid_string(
                                    LipidLevel.MOLECULAR_SPECIES
                                )
                            else:
                                molecular_species = lipid_parser.parse(
                                    molecular_species
                                ).get_lipid_string(LipidLevel.SN_POSITION)

                        sn_score = f"{sn_score:.4f}"
                        if total_db_score != "":
                            total_db_score = f"{total_db_score:.4f}"

                        db_info = lipid.get("db_score", [])
                        db_position, db_score, db_angle = IO_eadentify.format_lists(db_info)
                        f.write(
                            f"{mz}\t{rt}\t{sum_species}\t{adduct}\t{molecular_species}\t{sn_score}\t{total_db_score}\t{db_position}\t{db_score}\t{db_angle}\t{idx}\t{lipid_class}\t{scan_idx}\n"
                        )

                # Increment the scan index
                scan_idx += 1

    @staticmethod
    def save_as_mgf(
        spectrums,
        filename: str,
        export_style: str = "matchms",
    ):
        """
        Saves the given spectra in the MGF file format.

        Parameters
        ----------
        spectrums : list of Spectrum
            Spectra to be saved
        filename : str
            Path to the MGF file
        export_style : str, optional
            The style of the MGF file. Supported values are "matchms" and "msdial".
            The default is "matchms".
        """

        if not isinstance(spectrums, list):
            # Assume that input was single Spectrum
            spectrums = [spectrums]

        def spectrum_dict_generator(matchms_spectrums):
            """
            Generates dictionaries in the format expected by py_mgf
            """
            for spectrum in matchms_spectrums:
                spectrum_dict = {
                    "m/z array": spectrum.mz,
                    "intensity array": spectrum.intensity,
                    "params": {
                        "pepmass": spectrum.precursor,
                        "scan": spectrum.scan_index,
                        "rt": spectrum.scan_time,
                    },
                }
                yield spectrum_dict

        py_mgf.write(
            spectrum_dict_generator(spectrums),
            filename,
            key_order=["pepmass", "scan", "rt"],
            file_mode="a",
        )

    @staticmethod
    def save_as_mzml(
        scans,
        output_folder: str,
        filename: str,
    ) -> None:
        """
        Saves the given scans to a mzML file.

        Parameters
        ----------
        scans : list of Spectrum
            Spectra to be saved
        output_folder : str
            The output folder
        filename : str
            The filename of the output file
        """
        exp = oms.MSExperiment()
        # dummy ms1, with out this peaks are not seen in the visulization tools
        spectrum = oms.MSSpectrum()
        spectrum.set_peaks(([0], [0]))
        spectrum.setMSLevel(1)
        exp.addSpectrum(spectrum)

        for spec in scans:
            # Create a new spectrum
            spectrum = oms.MSSpectrum()
            # Set the retention time
            spectrum.setRT(spec.scan_time)
            # Set the MS level to 2
            spectrum.setMSLevel(2)
            # Set the instrument settings
            IS = oms.InstrumentSettings()
            IS.setPolarity(oms.IonSource.Polarity.POSITIVE)
            spectrum.setInstrumentSettings(IS)

            # Set the precursor
            p = oms.Precursor()
            p.setMZ(spec.precursor)
            spectrum.setPrecursors([p])

            # Add the raw data to the spectrum
            spectrum.set_peaks((spec.mz, spec.intensity))

            # Add the spectrum to the experiment
            exp.addSpectrum(spectrum)

        oms.MzMLFile().store(f"{output_folder}/{filename}.mzML", exp)
        del exp

class MSdialParser():
    def __init__(self, file_path: Path):
        """
        Initializes the MSdialParser with the given file path.
        """
        
        from pygoslin.parser.Parser import LipidParser

        self.lipid_parser = LipidParser()
        
        # Read and filter the file
        self.msdial_ead = pd.read_csv(file_path, sep="\t")
        self.msdial_ead = self.msdial_ead.dropna(subset=["MSMS spectrum"])
        self.msdial_ead = self.msdial_ead[
            (self.msdial_ead["Comment"] == "Annotation method: EieioDatabase_1") &
            (self.msdial_ead["Isotope"] == 0)
        ]

        # Select relevant columns
        cols = [
            "RT (min)", "Precursor m/z", "Name", "Adduct", "Ontology",
            "Reverse dot product", "Matched peaks count",
            "Matched peaks percentage", "Total score"
        ]
        self.msdial_ead = self.msdial_ead[cols].copy()

        # Replace comma with dot in numeric columns and convert to float
        numeric_cols = [
            "Precursor m/z", "RT (min)", "Reverse dot product",
            "Matched peaks count", "Matched peaks percentage", "Total score"
        ]
        for col in numeric_cols:
            self.msdial_ead[col] = self.msdial_ead[col].astype(str).str.replace(",", ".").astype(float)

        # Clean lipid name
        self.msdial_ead["Name"] = (
            self.msdial_ead["Name"]
            .str.replace(r"^w/o MS2: ", "", regex=True)
            .str.split("|").str[-1]
            .str.replace("/0:0", "")
        )
                
    def lipid_info(self, name):
        try:
            parsed = self.lipid_parser.parse(name)
            level_name = parsed.lipid.info.level.name
        except Exception:
            parsed, level_name = "UNDEFINED", "UNDEFINED"
        return pd.Series([parsed, level_name], index=["parsed_lipid", "parsed_lipid_name"])

    def check_db(self, lipid):
        try:
            db_defined = any(isinstance(fa.double_bonds, dict) for fa in lipid.lipid.fa_list)
            db_check = lipid.lipid.info.db_num() > 0
        except Exception:
            db_defined, db_check = False, False
        return pd.Series([db_defined, db_check], index=["DB defined", "DB check"])
        
    def parse(self):
                                
        self.msdial_ead[["parsed_lipid", "parsed_lipid_name"]] = self.msdial_ead["Name"].apply(self.lipid_info)
        self.msdial_ead[["DB defined", "DB check"]] = self.msdial_ead["parsed_lipid"].apply(self.check_db)

        # Standardize lipid structure label
        self.msdial_ead["parsed_lipid_name"] = self.msdial_ead["parsed_lipid_name"].str.replace(
            "COMPLETE_STRUCTURE", "STRUCTURE_DEFINED"
        )

        return self.msdial_ead
    
# TODO: Add other tools parser as class functions here


class ParseSearchEngine():
    def __init__(self):
        pass
    
    @staticmethod
    def parse(file_path: Path, search_engine: str):
        
        if search_engine == "msdial":
            from eadentify.read_write import MSdialParser
            parser_msdial = MSdialParser(file_path)
            
            return parser_msdial.parse()
        # TODO: Add other tools parser here
            
            