import datetime
import logging
from concurrent.futures import ProcessPoolExecutor, as_completed

import yaml
from pygoslin.parser.Parser import LipidParser

import gc
from eadentify import __version__
from eadentify.config import ConfigParser
from eadentify.experiment import Experiment
from eadentify.identification import Identification
from eadentify.read_write import IO_eadentify

logger = logging.getLogger(__name__)


def get_ms_files(config):
    try:
        logger.info("Getting mass spectrometry files from import directory.")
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
        logger.error(f"Error while getting mass spectrometry files: {e}", exc_info=True)
        raise


def process_file(file_path, config, lipid_identifier, lipid_parser):
    
    io = IO_eadentify()
    file_name = file_path.stem  
    
    try:
        logger.info(f"Processing file: {file_name}")

        if file_path.suffix.lower() == ".mgf":
            logger.info("File is in MGF format. Initializing Experiment class.")
            exp = Experiment(
                mgf_file=str(file_path),
                rt_tolerance=config.rt_tolerance,
                mz_tolerance=config.mz_tolerance,
                median_factor=config.median_factor,
                combine_spectra=config.combine_spectra,
            )
        elif file_path.suffix.lower() == ".mzml":
            logger.info("File is in mzML format. Initializing Experiment class.")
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
            identifier=lipid_identifier,
            tolerance=config.mz_tolerance,
            hg_tolerance=config.hg_tolerance,
            percentage_headgroups=config.percentage_headgroups,
            sn_tolerance=config.sn_tolerance,
            db_tolerance=config.db_tolerance,
            percentile=config.percentile,
            show_progress=config.show_progress,
            show_max=config.show_max,
        )

        if config.write_results:
            logger.info("Writing results to output directory.")
            results_dir = config.output_dir / "results"
            results_dir.mkdir(parents=True, exist_ok=True)

            logger.info("Writing results: %s", file_name)
            io.write_identifications(
                lipids,
                lipid_parser,
                name=file_name,
                output_folder=results_dir,
            )

            ms2_dir = results_dir / "MS2_scans"
            ms2_dir.mkdir(parents=True, exist_ok=True)

            logger.info("Saving MS2 scans: %s", file_name)
            io.save_as_mzml(scans, ms2_dir, f"{file_name}_MS2")       

        return file_name, lipids, scans

    except Exception as e:
        logger.error(f"Error processing file {file_name}: {e}", exc_info=True)
        return file_name, f"Error: {e}"


def process_files_parallel(mzml_files, config):
    number_of_cpu = config.number_of_cpu

    results = []
    lipid_identifier = Identification()
    lipid_parser = LipidParser()
    
    try:
        logger.info("Initializing parallel processing.")
        with ProcessPoolExecutor(max_workers=number_of_cpu) as executor:
            futures = {
                executor.submit(process_file, file, config, lipid_identifier, lipid_parser): file for file in mzml_files
            }

            for future in as_completed(futures):
                file = futures[future]
                try:
                    result = future.result()
                    results.append(result)
                except Exception as e:
                    results.append((file, f"Error: {e}"))
                    raise
    except Exception as e:
        logger.error(f"Error in parallel processing: {e}", exc_info=True)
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
            logger.info("Parallel will be processing.")
            results = process_files_parallel(mzml_files, config)
        else:
            logger.info("Single-threaded processing.")
            lipid_parser = LipidParser()
            lipid_identifier = Identification()
            results = [process_file(file, config, lipid_identifier, lipid_parser) for file in mzml_files]
            
        del results
        logger.info("Processing completed for all files.")
        gc.collect()
                
    except Exception as e:
        logger.error(f"Error in EAD identification process: {e}", exc_info=True)
        raise

    finally:
        file_handler.close()
        base_logger.removeHandler(file_handler)
