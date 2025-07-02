import logging
import os
from copy import deepcopy
from typing import List, Optional, Union

import pandas as pd
from scipy.stats import mode
from sklearn.cluster import AgglomerativeClustering
from tqdm import tqdm

from eadentify import utils
from eadentify.identification import Identification
from eadentify.read_write import IO_eadentify
from eadentify.spectrum import Spectrum

logger = logging.getLogger(__name__)


class Experiment:

    spectra: List[Spectrum]
    normalisation: Union[str, None]
    ms_df: pd.DataFrame

    def __init__(
        self,
        mzml_file: Optional[str] = None,
        mgf_file: Optional[str] = None,
        spectra: Optional[List["Spectrum"]] = None,
        combine_spectra: bool = True,
        **kwargs,
    ):

        if not any([spectra, mgf_file, mzml_file]):
            raise ValueError(
                "One of 'eadentify.Spectrum', 'mgf', or 'mzML' must be provided"
            )

        io = IO_eadentify()
        
        # read data from mzML at the file path
        if mzml_file:
            logger.info(f"Reading mzML file: {mzml_file}")
            self.file_name = os.path.basename(mzml_file)
            self.ms_df = io.readMZML(mzml_file)
            if combine_spectra:
                logger.info(
                    f"MS2 spectra are automaticly merged: {self.file_name}",
                )

                self.spectra = self.runMS2SpectrumMerge(**kwargs)
            else:
                self.spectra = io.readOpenMSExp(self.ms_df)

        if mgf_file:
            logger.info(f"Reading MGF file: {mgf_file}")
            self.file_name = os.path.basename(mgf_file)
            self.ms_df = io.readMGF(mgf_file)
            if combine_spectra:
                logger.info(
                    f"MS2 spectra are automaticly merged: {self.file_name}",
                )
                self.spectra = self.runMS2SpectrumMerge(**kwargs)
            else:
                logger.info("Reading spectra from MGF without merging")
                self.spectra = io.readOpenMSExp(self.ms_df)

        # import via list of spectra
        if spectra:
            self.file_name = ""
            self.spectra = spectra
            # TODO: Combine option will be added here

    def __copy__(self):
        cls = self.__class__
        new_inst = cls.__new__(cls)
        for attr in self.__slots__:
            setattr(new_inst, attr, getattr(self, attr, None))
        return new_inst

    def __deepcopy__(self, memodict: dict = None):
        if memodict is None:
            memodict = {}
        cls = self.__class__
        result = cls.__new__(cls)
        memodict[id(self)] = result
        for attr in self.__slots__:
            setattr(result, attr, deepcopy(getattr(self, attr, None), memodict))
        return result

    def copy(self, deep: bool = False):
        if deep:
            return self.__deepcopy__()
        return self.__copy__()

    def get_spectra_of_level(self, level: int):

        for spectrum in self.spectra:
            if spectrum.level == level:
                yield spectrum

    def runMS2SpectrumMerge(
        self,
        rt_tolerance: float = 30.0,
        mz_tolerance: float = 0.01,
        mz_binning_width: float = 0.05,
        median_factor: int = 2,
        show_progress=False,
    ) -> "Experiment":

        logger.info("Running MS2 Spectrum Merge: %s", self.file_name)
        exclude = []
        SpectrumList = []
        if show_progress:
            progress = tqdm(self.ms_df.iterrows(), total=self.ms_df.shape[0])
        else:
            progress = self.ms_df.iterrows()
        for idx, spec in progress:
            # for idx, spec in self.ms_df.iterrows():
            if idx in exclude:
                continue
            # TODO: option to tolerance as ppm
            mz_pass = abs(self.ms_df["PrecursorMz"] - spec.PrecursorMz) <= mz_tolerance
            spectrum_df = self.ms_df.loc[mz_pass].copy()
            model = AgglomerativeClustering(
                distance_threshold=rt_tolerance,
                n_clusters=None,
            )
            specarray = spectrum_df[["PrecursorMz", "RT"]].to_numpy()
            if len(specarray) == 1:
                merged_spectra = utils.summing_spectra(
                    spectrum_df, bin_width=mz_binning_width, mt=median_factor
                )
                SpectrumList.append(merged_spectra)
                continue
            model = model.fit(spectrum_df[["PrecursorMz", "RT"]].to_numpy())
            y_pred = model.labels_.astype(int)
            spectrum_df.loc[:, "cluster"] = y_pred
            exclude.extend(spectrum_df.index.to_list())
            for cluster in set(y_pred):
                cluster_df = spectrum_df[spectrum_df.cluster == cluster]
                merged_spectra = utils.summing_spectra(
                    cluster_df, bin_width=mz_binning_width, mt=median_factor
                )
                SpectrumList.append(merged_spectra)

        return SpectrumList

    def runLipidIdentification(
        self,
        identifier: Optional[Identification] = None,
        tolerance=0.01,
        hg_tolerance=0.025,
        percentage_headgroups=0.5,
        sn_tolerance=0.025,
        db_tolerance=0.025,
        percentile=95,
        show_max=3,
        median_factor=1,
        median_filtering=False,
        show_progress=False,
    ):

        if tolerance is None:
            tolerance = 0.01

        identifier = identifier or Identification()

        scans = []
        logger.info(f"Running MS2 Spectrum Identification: {self.file_name}")
        if show_progress:
            progress = tqdm(self.spectra, total=len(self.spectra))
        else:
            progress = self.spectra
        identified_lipids = []
        for spec in progress:
            # Additional filtering
            if median_filtering:
                spec.mz, spec.intensity = utils.median_threshold(
                    spec.mz, spec.intensity, median_factor
                )

            # Step 1: Determine Noise via Most Frequent Intensity
            is_empty = spec.intensity.size == 0
            if is_empty:
                continue
            noise_intensity = mode(spec.intensity).mode

            # Step 2: Calculat  e S/N
            # max_peak_intensity = np.max(spec.intensity)
            # sn_ratio = max_peak_intensity / noise_intensity
            # if sn_ratio < 10:
            #     continue
            # valid_indices = spec.intensity != noise_intensity
            # spec.intensity = spec.intensity[valid_indices]
            # spec.mz = spec.mz[valid_indices]

            identified_lipid = identifier.identification_pipeline(
                spec,
                tolerance=tolerance,
                hg_tolerance=hg_tolerance,
                percentage_headgroups=percentage_headgroups,
                sn_tolerance=sn_tolerance,
                db_tolerance=db_tolerance,
                percentile=percentile,
                show_top=show_max,
            )

            if not identified_lipid.empty:
                identified_lipids.append(identified_lipid)
                scans.append(spec)

        return identified_lipids, scans
