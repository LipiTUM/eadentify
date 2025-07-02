import logging
from math import comb
from typing import Optional, Tuple, Union

import numpy as np
from pyteomics.mass import calculate_mass

logger = logging.getLogger(__name__)

def match_check(
    target_list: np.ndarray,
    ref_list: np.ndarray,
    target_int: np.ndarray,
    ref_int: Optional[np.ndarray] = None,
    tolerance: float = 0.01,
) -> Union[
    Tuple[np.ndarray, np.ndarray, np.ndarray],
    Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
]:

    diffs = np.abs(ref_list[:, np.newaxis] - target_list) <= tolerance

    if not np.any(diffs):
        if ref_int is not None:
            return np.empty(0), np.empty(0), np.empty(0), np.empty(0)
        return np.empty(0), np.empty(0), np.empty(0)

    matched_refs = []
    matched_ref_intensities = []
    matched_targets = []
    matched_target_intensities = []

    for idx, mask in enumerate(diffs):
        if not np.any(mask):
            continue

        matched_intensities = target_int[mask]
        matched_values = target_list[mask]

        max_idx = np.argmax(matched_intensities)

        matched_refs.append(ref_list[idx])
        matched_targets.append(matched_values[max_idx])
        matched_target_intensities.append(matched_intensities[max_idx])

        if ref_int is not None:
            matched_ref_intensities.append(ref_int[idx])

    matched_refs = np.round(np.array(matched_refs), 4)
    matched_targets = np.round(np.array(matched_targets), 4)
    matched_target_intensities = np.round(np.array(matched_target_intensities), 4)

    if ref_int is not None:
        matched_ref_intensities = np.round(np.array(matched_ref_intensities), 4)
        return (
            matched_refs,
            matched_ref_intensities,
            matched_targets,
            matched_target_intensities,
        )

    return matched_refs, matched_targets, matched_target_intensities


def pscore(n, k, q):
    # n, total number of theoretical ions
    # k, number of matched ions in spectrum
    # q, top q peaks
    s = 0
    # Approximation probability of getting at least k matches by chance
    for j in range(k, n + 1):
        s += comb(n, j) * (q / 100) ** j * (1 - (q / 100)) ** (n - j)

    s = -10 * np.log10(s)

    return round(s, 2)


def calc_angles(matched_peaks, matched_intensities):
    adj_alpha = abs(matched_peaks[0] - matched_peaks[1])
    opp_alpha = matched_intensities[0] - matched_intensities[1]

    adj_beta = abs(matched_peaks[1] - matched_peaks[2])
    opp_beta = matched_intensities[2] - matched_intensities[1]

    def calculate_angle(opp, adj):
        if adj != 0:
            return round(np.degrees(np.arctan(opp / adj)), 2)
        return np.nan

    alpha = calculate_angle(opp_alpha, adj_alpha)
    beta = calculate_angle(opp_beta, adj_beta)

    gamma = (
        round(180 - (alpha + beta), 2)
        if not np.isnan(alpha) and not np.isnan(beta)
        else np.nan
    )

    return alpha, beta, gamma


def sn_score(
    peaks,
    intensity,
    tolerance,
    fragment,
    window_sum,
):
    n = len(fragment)
    q = round(n * 1.1)

    matched_peaks, matched_fragments, matched_intensities = match_check(
        peaks, fragment, intensity, tolerance=tolerance
    )

    sn_specific = fragment[0]
    indices = np.where(np.isclose(matched_peaks, sn_specific, atol=tolerance))[0]

    if indices.size > 0:
        # Get the index and corresponding intensity
        index = indices[0]
        intensity_of_sn_specific = matched_intensities[index]
    else:
        intensity_of_sn_specific = 0

    if len(matched_peaks) < 3:
        score = 0
        return score

    k = len(matched_peaks)
    match_score = pscore(n, k, q)

    max_score = pscore(n, n, q)
    normalized_p_score = match_score / max_score

    # score = (normalized_p_score * matched_intensities.mean()) + (
    #     intensity_of_sn_specific / np.sort(matched_intensities)[-3:].sum()
    # )
    intensity_score = matched_intensities.sum() / window_sum

    score = (
        (0.6 * normalized_p_score)
        + (0.4 * intensity_score)
        + intensity_of_sn_specific / window_sum
    )

    return round(score, 4)


def db_score(
    precursor_mz: float,
    mz_array,
    int_array,
    molecular_species,
    db_ref,
    db_check,
    precursor_peaks,
    tolerance,
):

    if (db_ref.size == 0) or (not db_check):
        return 0, []

    precursor_mask = np.any(
        [np.isclose(mz_array, peak, atol=4) for peak in precursor_peaks],
        axis=0,
    )

    mz_array = mz_array[~precursor_mask]
    int_array = int_array[~precursor_mask]

    db_score = []
    total_score = 0
    db_num = molecular_species.lipid.info.db_num()
    for fa in molecular_species.lipid.fa_list:
        sn = []
        dbs = fa.double_bonds
        if not isinstance(dbs, dict):
            db_score.append([])
            continue

        db_dict = dbs
        for idx, db_loc in enumerate(sorted(db_dict)):
            idx = len(db_dict) - 1 - idx
            omega = fa.num_carbon - db_loc
            middle_peak = (
                precursor_peaks[0]
                - ((omega) * calculate_mass("C1H2"))
                - calculate_mass("H1")
                + (idx * calculate_mass("H2"))
            )
            left_peak = middle_peak - calculate_mass("C2H3")
            right_peak = middle_peak + calculate_mass("C2H4")

            window_left = left_peak - 5
            window_right = right_peak + 5

            ref_mask = (db_ref >= window_left) & (db_ref <= window_right)
            mz_mask = (mz_array >= window_left) & (mz_array <= window_right)

            ref_spec_window = db_ref[ref_mask]
            window_peaks = mz_array[mz_mask]

            if len(window_peaks) < len(db_ref) * 0.2:
                continue

            window_intensity = int_array[mz_mask]
            minmax = window_intensity.max() - window_intensity.min()
            if minmax == 0:
                continue
            intensity_scaled = (window_intensity - window_intensity.min()) / minmax

            db_matches = match_check(
                window_peaks,
                np.array([left_peak, middle_peak, right_peak]),
                intensity_scaled,
                tolerance=tolerance,
            )

            if (db_matches is None) or (len(db_matches[0]) < 3):
                gamma = 0
                alpha = 0
                beta = 0
            else:
                minmax = (db_matches[1] - db_matches[1].min()) / (
                    db_matches[1].max() - db_matches[1].min()
                )
                minmax += 0.01

                alpha, beta, gamma = calc_angles(
                    minmax,
                    db_matches[2],
                )
            # Calculate the score
            n = len(ref_spec_window)
            q = round(n * 1.5)

            if n < 1:
                continue

            sorted_idx = np.argsort(window_intensity)[::-1][:q]
            top_peaks = window_peaks[sorted_idx]
            top_int = window_intensity[sorted_idx]

            matched = match_check(
                top_peaks,
                ref_spec_window,
                top_int,
                tolerance=tolerance,
            )

            if matched is None:
                score = 0
            else:
                k = len(matched[0])
                score = pscore(n, k, q)
            max_score = pscore(n, n, q)
            norm_score = score / max_score

            total_score += round(norm_score, 4)
            sn.append((db_loc, round(norm_score, 4), gamma))

        db_score.append(sn)
    total_score = total_score / db_num

    if total_score < 0.15:
        total_score = 0

    return total_score, db_score
