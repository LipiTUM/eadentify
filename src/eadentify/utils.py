import logging

import numpy as np
from pygoslin.domain.LipidLevel import LipidLevel

from eadentify.spectrum import Spectrum

logger = logging.getLogger(__name__)


def ppm_to_mz(mz: float, ppm: float):
    return mz * 1e-6 * ppm


def median_threshold(mz, intensity, factor=1):

    noise_threshold = np.median(intensity[intensity > 0.0]) * factor
    mask = intensity > noise_threshold
    mz = mz[mask]
    intensity = intensity[mask]

    return mz, intensity


def summing_spectra(spectrum_df, bin_width: float = 0.005, mt: float = 5.0):

    precursor = round(spectrum_df.PrecursorMz.mean(), 4)
    rt = spectrum_df.RT.mean() / 60

    bin_edges = np.arange(100, 1501, bin_width)
    binned_int = np.zeros(len(bin_edges))
    binned_mz = np.zeros(len(bin_edges))
    binned_cnt = np.zeros(len(bin_edges))

    for _, spec in spectrum_df.iterrows():
        mz = spec["mzarray"]
        intensity = spec["intarray"]
        mz, intensity = median_threshold(mz, intensity, mt)

        bin_index = np.digitize(mz, bin_edges)
        weighted_sum_mz = np.bincount(
            bin_index, weights=mz * intensity, minlength=len(bin_edges)
        )

        bins, counts = np.unique(bin_index, return_counts=True)
        binned_cnt[bins] += counts
        binned_mz += weighted_sum_mz
        np.add.at(binned_int, bin_index, intensity)

    # Remove bins where intensity is 0
    non_zero_bins = binned_int != 0
    binned_cnt = binned_cnt[non_zero_bins]
    # Calculate the weighted average of 'mz' values within each bin
    binned_mz = binned_mz[non_zero_bins] / binned_int[non_zero_bins]
    binned_int = binned_int[non_zero_bins]
    # Take mz in between 135 - percursor+5
    mask = (mz > 90) & (mz < precursor + 5)
    mz = mz[mask]
    intensity = intensity[mask]

    spectrum_data = {
        "level": 2,
        "name": f"{precursor}_{rt}",
        "intensity": binned_int,
        "mz": binned_mz,
        "tic": None,
        "scan_index": 1,
        "precursor": precursor,
        "scan_time": round(rt, 2),
    }
    total_ms2_spectrum = Spectrum(**spectrum_data)

    return total_ms2_spectrum


def parse_structure_defined(molecular_species):
    lipid_class = molecular_species.get_extended_class()
    fa_list = molecular_species.lipid.fa_list
    fa_list_sorted = sorted(
        [fa.to_string(LipidLevel.STRUCTURE_DEFINED) for fa in fa_list]
    )

    molecular_species_name = f"{lipid_class} {'_'.join(fa_list_sorted)}"

    return molecular_species_name



