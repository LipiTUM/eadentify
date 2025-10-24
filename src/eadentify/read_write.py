import os
from pathlib import Path
from typing import List

import h5py
import pandas as pd
import numpy as np
import pyopenms as oms
import pyteomics.mgf as py_mgf
from pygoslin.domain.LipidLevel import LipidLevel
from pyteomics import mgf

from eadentify.spectrum import Spectrum


def readMZML(file: str, returnMS2only: bool = True):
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
            experiment.getSpectrum(idx).getPrecursors()[0].getMZ() for idx in df.index
        ]
        df = df[["PrecursorMz", "RT", "mzarray", "intarray"]]
    else:
        df = experiment.get_df()

    return df


def readMGF(
    file: str,
    platform: str = "msdial",
):

    df = pd.DataFrame(columns=["PrecursorMz", "RT", "mzarray", "intarray"])
    fixed_file = Path(file)
    fixed_file.write_text(fixed_file.read_text().replace(":", "=").replace(",", "."))
    if platform.lower() == "mzmine":
        mgf_file = mgf.read(file, index_by_scans=True)
    elif platform.lower() == "msdial":
        mgf_file = mgf.read(file)
    else:
        raise ValueError("Platform not recognized")
    scan_idx = 1
    for spec in mgf_file:
        mz = spec["m/z array"].reshape(-1)
        intensity = spec["intensity array"].reshape(-1)
        # Handle RT conversion
        rt_seconds = spec["params"].get("rtinseconds")
        rt_minutes = spec["params"].get("rtinminutes")

        if rt_seconds is not None:
            rt = float(rt_seconds) / 60.0  # Convert seconds to minutes
        elif rt_minutes is not None:
            rt = float(rt_minutes)
        else:
            rt = None
        precursor = spec["params"]["pepmass"][0]
        df.loc[scan_idx] = [precursor, rt, mz, intensity]
        scan_idx += 1

    cleaned_df = df[(df["mzarray"].map(len) > 0) & (df["intarray"].map(len) > 0)]

    return cleaned_df


def readOpenMSExp(df):
    SpectrumList = []
    for idx, spec in df.iterrows():
        spectrum_data = {
            "level": 2,
            "name": f"{spec.PrecursorMz}_{spec.RT}",
            "intensity": spec.intarray,
            "mz": spec.mzarray,
            "tic": spec.intarray.sum(),
            "scan_index": idx,
            "precursor": spec.PrecursorMz,
            "scan_time": spec.RT,
        }
        SpectrumList.append(Spectrum(**spectrum_data))
    return SpectrumList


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


def write_identifications(
    candidates,
    lipid_parser,
    name: str = "result",
    prefix: str = "_identification",
    output_folder: str = "./",
):

    adduct_mapping = {"+H+": "[M+H]+", "+Na+": "[M+Na]+", "+NH4+": "[M+NH4]+"}

    scan_idx = 2

    with open(f"{output_folder}/{name}{prefix}.tsv", "w") as f:
        header = (
            "m/z\tRT\tLipid Species\tAdduct\tMolecular Species\t"
            "Sn Score\tTotal Double Bond Score\tDouble Bond Position\t"
            "Double Bond Score\tDouble Bond Angle\tRank\tLipid Class\tMSMS Scan Idx\n"
        )
        f.write(header)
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
                    db_position, db_score, db_angle = format_lists(db_info)
                    f.write(
                        f"{mz}\t{rt}\t{sum_species}\t{adduct}\t{molecular_species}\t{sn_score}\t{total_db_score}\t{db_position}\t{db_score}\t{db_angle}\t{idx}\t{lipid_class}\t{scan_idx}\n"
                    )

            scan_idx += 1


def save_as_mgf(
    spectrums,
    filename: str,
    export_style: str = "matchms",
):

    if not isinstance(spectrums, list):
        # Assume that input was single Spectrum
        spectrums = [spectrums]

    def spectrum_dict_generator(matchms_spectrums):
        """Generates dictionaries in the format expected by py_mgf"""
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
            return [spectrum_dict]

    py_mgf.write(
        spectrum_dict_generator(spectrums),
        filename,
        key_order=["pepmass", "scan", "rt"],
        file_mode="a",
    )


def save_as_mzml(
    scans,
    output_folder: str,
    filename: str,
):
    exp = oms.MSExperiment()
    # dummy ms1, with out this peaks are not seen in the visulization tools
    spectrum = oms.MSSpectrum()
    spectrum.set_peaks(([0], [0]))
    spectrum.setMSLevel(1)
    exp.addSpectrum(spectrum)

    for spec in scans:
        spectrum = oms.MSSpectrum()
        spectrum.setRT(spec.scan_time)
        spectrum.setMSLevel(2)
        # spectrum.setMetaValue("description", spec.scan_index)
        spectrum.setType(oms.SpectrumSettings.SpectrumType.CENTROID)

        IS = oms.InstrumentSettings()
        IS.setPolarity(oms.IonSource.Polarity.POSITIVE)
        spectrum.setInstrumentSettings(IS)

        p = oms.Precursor()
        p.setMZ(spec.precursor)
        spectrum.setPrecursors([p])

        # Add raw data to spectrum
        spectrum.set_peaks((spec.mz, spec.intensity))

        # Add spectrum to MSExperiment
        exp.addSpectrum(spectrum)

    oms.MzMLFile().store(f"{output_folder}/{filename}.mzML", exp)
