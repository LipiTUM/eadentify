import logging

import h5py
import numpy as np

logger = logging.getLogger(__name__)


class Spectrum:

    __slots__ = [
        # properties of ALL spectra
        "name",
        "intensity",
        "mz",
        "level",
        "tic",
        "scan_time",
        "scan_index",
        # properties of MS1 spectra only
        "scan_window",
        # properties of MS2 spectra only
        "precursor",
        "isolation_window",
        # optional external spectra information
        "adduct",
        "electron_current",
        "kinetic_energy",
        "normalised",
        # internally computed parameters
        "peak_indices",
    ]

    name: str
    intensity: np.ndarray
    mz: np.ndarray
    level: int
    tic: float
    scan_time: float
    scan_index: int

    precursor: float
    scan_window: tuple
    isolation_window: tuple

    adduct: str
    electron_current: float
    kinetic_energy: float
    normalised: bool

    peak_indices: np.ndarray

    def __init__(self, **kwargs):
        for key in self.__slots__:
            setattr(self, key, kwargs.get(key, None))

    @classmethod
    def from_pyteomics(cls, spectrum: dict, **kwargs):
        if spectrum["ms level"] > 2:
            raise ValueError(
                "Only MS1 and MS2 spectra are currently supported, but "
                f"MS{spectrum['level']} given"
            )

        # name = spectrum["spectrum title"]
        intensity = spectrum["intensity array"].reshape(-1)
        mz = spectrum["m/z array"].reshape(-1)
        level = spectrum["ms level"]
        tic = spectrum["total ion current"]
        try:
            scan_window = spectrum["scanList"]["scan"][0]
            try:
                scan_time = scan_window["scan start time"]
            except KeyError:
                scan_time = np.nan
            try:
                scan_window = scan_window["scanWindowList"]
                scan_window = (
                    scan_window["scanWindow"][0]["scan window lower limit"],
                    scan_window["scanWindow"][0]["scan window upper limit"],
                )
            except KeyError:
                scan_window = (np.nan, np.nan)
        except KeyError:
            scan_time = np.nan
            scan_window = (np.nan, np.nan)
        scan_index = spectrum["index"]

        precursor = np.nan
        isolation_window = (np.nan, np.nan)

        try:
            if level > 1:
                prec = spectrum["precursorList"]["precursor"][0]
                prec_data = prec["selectedIonList"]["selectedIon"][0]
                precursor = prec_data["selected ion m/z"]
                prec_target = prec_data["isolationWindow"][
                    "isolation window target m/z"
                ]
                prec_low = prec_data["isolationWindow"]["isolation window lower offset"]
                prec_up = prec_data["isolationWindow"]["isolation window upper offset"]
                isolation_window = (prec_target - prec_low, prec_target + prec_up)

        except KeyError:
            pass

        spec = {
            # "name": name,
            "intensity": intensity,
            "mz": mz,
            "level": level,
            "tic": tic,
            "scan_time": scan_time,
            "scan_index": scan_index,
            "scan_window": scan_window,
            "precursor": precursor,
            "isolation_window": isolation_window,
        }

        return cls(**spec, **kwargs)

    @classmethod
    def from_arrays(
        cls,
        mz: np.ndarray,
        intensity: np.ndarray,
        level: int,
        **kwargs,
    ):

        spec = {
            "mz": mz,
            "intensity": intensity,
            "level": level,
        }
        return cls(**spec, **kwargs)

    @classmethod
    def from_hdf5(cls, hdf5_dataset: h5py.Dataset, **kwargs):

        mz = hdf5_dataset[0, :]
        intensity = hdf5_dataset[1, :]

        attributes = hdf5_dataset.attrs
        scan_index = attributes["scan_index"]
        name = attributes["name"]
        level = attributes["level"]
        tic = attributes["tic"]
        scan_time = attributes["scan_time"]
        if level == 2:
            precursor = attributes["precursor"]
        else:
            precursor = None
        polarity = attributes["polarity"]

        spec = {
            "name": name,
            "mz": mz,
            "intensity": intensity,
            "level": level,
            "tic": tic,
            "scan_time": scan_time,
            "scan_index": scan_index,
            "precursor": precursor,
        }
        return cls(**spec, **kwargs)

    def __lt__(self, other):
        return self.scan_index < other.scan_index

    def __copy__(self):
        cls = self.__class__
        new_inst = cls.__new__(cls)
        for attr in self.__slots__:
            setattr(new_inst, attr, getattr(self, attr, None))
        return new_inst

    def copy(self):
        return self.__copy__()

    def identify_peaks(self):
        if self.peak_indices is None:
            pass
        return self.peak_indices
