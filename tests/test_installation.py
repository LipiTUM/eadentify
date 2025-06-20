import os
import pytest
from importlib.resources import files

def test_data_files_exist():
    """Check if bundled data files are accessible."""
    data_files = [
        # Example paths (adjust based on your actual structure)
        "eadentify/database/some_data.json",
        "eadentify/database/some_data.csv",
        "eadentify/database/ead_database/some_lipids.h5",
        "eadentify/database/alex123/some_spectra.h5",
    ]

    missing_files = []
    for file_path in data_files:
        try:
            # Use importlib.resources to access package data
            resource = files("eadentify").joinpath(file_path)
            if not resource.is_file():
                missing_files.append(file_path)
        except Exception:
            missing_files.append(file_path)

    assert not missing_files, f"Missing or inaccessible data files: {missing_files}"

def test_h5py_file_loading():
    """Test if HDF5 files can be opened with h5py."""
    try:
        import h5py
    except ImportError:
        pytest.skip("h5py not installed")

    h5_files = [
        "eadentify/database/ead_database/some_lipids.h5",
        "eadentify/database/alex123/some_spectra.h5",
    ]

    for file_path in h5_files:
        try:
            with h5py.File(files("eadentify").joinpath(file_path), "r") as f:
                assert isinstance(f, h5py.File), f"Failed to open {file_path}"
        except Exception as e:
            pytest.fail(f"Could not read {file_path}: {str(e)}")
