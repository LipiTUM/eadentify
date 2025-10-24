import datetime
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed

import yaml
from pygoslin.parser.Parser import LipidParser

from eadentify import __version__
from eadentify.config import ConfigParser
from eadentify.experiment import Experiment
from eadentify.read_write import save_as_mzml, write_identifications

logger = logging.getLogger(__name__)


def get_ms_files(config):
    try:
        logger.debug("Getting mass spectrometry files from import directory.")
        folder = config.import_dir
        ms_files = [
            file
            for file in folder.iterdir()
            if file.is_file() and file.suffix.lower() in (".mzml", ".mgf")
        ]
        folder_num = len(ms_files)
        logger.info(
            f"Found {folder_num} mass spectrometry files (mzML/MGF) in the folder."
        )
        return ms_files
    except Exception as e:
        logger.error(f"Error while getting mass spectrometry files: {e}")
        logger.debug("Exception details:", exc_info=True)
        raise


def process_file(file_path, config):
    lipid_parser = LipidParser()
    file_name = file_path.stem  # Gets the filename without extension

    try:
        logger.debug(f"Processing file: {file_path}")

        if file_path.suffix.lower() == ".mgf":
            logger.debug("File is in MGF format. Initializing Experiment class.")
            exp = Experiment(
                mgf_file=str(file_path),
                rt_tolerance=config.rt_tolerance,
                mz_tolerance=config.mz_tolerance,
                median_factor=config.median_factor,
                combine_spectra=config.combine_spectra,
                search_engine=config.search_engine,
            )
        elif file_path.suffix.lower() == ".mzml":
            logger.debug("File is in mzML format. Initializing Experiment class.")
            exp = Experiment(
                mzml_file=str(file_path),
                rt_tolerance=config.rt_tolerance,
                mz_tolerance=config.mz_tolerance,
                median_factor=config.median_factor,
                combine_spectra=config.combine_spectra,
            )
        else:
            logger.error(f"Unsupported file format: {file_path}")
            raise ValueError(f"Unsupported file format: {file_path}")

        lipids, scans = exp.runLipidIdentification(
            tolerance=config.mz_tolerance,
            hg_tolerance=config.hg_tolerance,
            percentage_headgroups=config.percentage_headgroups,
            sn_tolerance=config.sn_tolerance,
            db_tolerance=config.db_tolerance,
            percentile=config.percentile,
            show_progress=config.show_progress,
            show_max=config.show_max,
            median_factor=config.median_factor,
            median_filtering=config.median_filtering,
        )

        if config.write_results:
            logger.debug("Writing results to output directory.")
            results_dir = config.output_dir / "results"
            results_dir.mkdir(parents=True, exist_ok=True)

            logger.info("Writing results: %s", file_name)
            write_identifications(
                lipids,
                lipid_parser,
                name=file_name,
                output_folder=results_dir,
            )

            ms2_dir = results_dir / "MS2_scans"
            ms2_dir.mkdir(parents=True, exist_ok=True)

            logger.info("Saving MS2 scans: %s", file_name)
            save_as_mzml(scans, ms2_dir, f"{file_name}_MS2")

        logger.info("Processed file: %s", file_name)
        return file_name, lipids, scans

    except Exception as e:
        logger.error(f"Error processing file {file_name}: {e}")
        logger.debug("Exception details:", exc_info=True)
        return file_name, f"Error: {e}"


def process_files_parallel(mzml_files, config):
    number_of_cpu = config.number_of_cpu

    results = []
    try:
        logger.debug("Initializing parallel processing.")
        with ProcessPoolExecutor(max_workers=number_of_cpu) as executor:
            futures = {
                executor.submit(process_file, file, config): file for file in mzml_files
            }

            for future in as_completed(futures):
                file = futures[future]
                try:
                    result = future.result()
                    results.append(result)
                except Exception as e:
                    logger.error(f"Error in processing for file {file}: {e}")
                    logger.debug("Exception details:", exc_info=True)
                    results.append((file, f"Error: {e}"))
    except Exception as e:
        logger.error(f"Error in parallel processing: {e}")
        logger.debug("Exception details:", exc_info=True)
        raise

    return results


def run(config_file: str):
    config = ConfigParser()
    config.parse(config_file)
    output_dir = config.output_dir
    log_level_str = config.log_level.upper()
    log_level = getattr(logging, log_level_str, logging.INFO)
    base_logger = logging.getLogger()
    formatter = logging.Formatter(
        "%(asctime)s - %(levelname)s - %(name)s::%(funcName)s %(message)s"
    )
    suffix = datetime.datetime.now().strftime("%Y_%m_%d-%H_%M_%S")
    output_dir.mkdir(parents=True, exist_ok=True)
    logging_output = output_dir / f"log_{suffix}.log"
    file_handler = logging.FileHandler(filename=logging_output)

    file_handler.setLevel(log_level)
    file_handler.setFormatter(formatter)
    base_logger.addHandler(file_handler)

    logger.info(f"EADentify version {__version__}")
    logger.info("Job executed with the following config:")
    logger.info(yaml.dump(config._config, sort_keys=False))

    do_parallel = config.do_parallel

    try:
        mzml_files = get_ms_files(config)

        if not mzml_files:
            logger.warning("No mzML files found in the folder.")
            raise FileNotFoundError

        if do_parallel:
            logger.info("Running parallel processing.")
            results = process_files_parallel(mzml_files, config)
        else:
            logger.info("Running single-threaded processing.")
            results = [process_file(file, config) for file in mzml_files]

        logger.info("Finished processing all files.")
        return results
    except Exception as e:
        logger.error(f"Error in EAD identification process: {e}")
        logger.debug("Exception details:", exc_info=True)
        raise

    finally:
        file_handler.close()
        base_logger.removeHandler(file_handler)
