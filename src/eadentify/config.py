import logging
from typing import Dict, Any
import yaml
from pathlib import Path

logger = logging.getLogger(__name__)
from pathlib import Path
from typing import Dict, Any
import yaml
import logging

logger = logging.getLogger(__name__)


class ConfigParser:
    """
    A class to parse and validate YAML configuration files
    with property-based access for all parameters.
    """

    def __init__(self):
        self._config: Dict[str, Any] = {}

        # Required keys for validation
        self._required_keys = {
            "sumspecies": ["rt_tolerance", "mz_tolerance"],
            "headgroup": ["hg_tolerance", "percentile"],
            "sn_position": ["sn_tolerance"],
            "db_position": ["db_tolerance"],
            "io": ["import_dir", "output_dir"],
        }

        # Optional parameters with defaults
        self._optional_params = {
            "io": {"write_results": True},
            "sumspecies": {"median_factor": 0.1},
            "headgroup": {"percentage_headgroups": 0.3},
            "process": {
                "show_max": 5,
                "combine_spectra": False,
                "show_progress": True,
                "do_parallel": False,
                "number_of_cpu": 1,
            },
        }

    def parse(self, config_file: str) -> None:
        """
        Parse, validate, set defaults, and generate dynamic properties.

        Args:
            config_file (str): Path to YAML config file.
        """
        try:
            logger.debug(f"Loading configuration file: {config_file}")
            with open(config_file, "r") as f:
                self._config = yaml.safe_load(f)

            self._validate_config()
            self._set_defaults()
            self._generate_param_properties()

        except FileNotFoundError:
            logger.error(f"Configuration file {config_file} not found.")
            raise
        except yaml.YAMLError as e:
            logger.error(f"Error parsing YAML file {config_file}: {e}")
            raise
        except KeyError as e:
            logger.error(f"Configuration validation error: {e}")
            raise

    def _validate_config(self) -> None:
        """Ensure all required sections and keys are present."""
        for section, keys in self._required_keys.items():
            if section not in self._config:
                raise KeyError(f"Missing section: {section}")
            for key in keys:
                if key not in self._config[section]:
                    raise KeyError(
                        f"Missing required parameter '{key}' in section '{section}'"
                    )

    def _set_defaults(self) -> None:
        """Set default values for optional parameters if missing."""
        for section, defaults in self._optional_params.items():
            if section not in self._config:
                self._config[section] = {}
            for key, default in defaults.items():
                self._config[section].setdefault(key, default)

    def _generate_param_properties(self) -> None:
        """
        Dynamically create properties for all parameters in all sections.
        Access like config.param_name directly.
        """
        for section, params in self._config.items():
            if not isinstance(params, dict):
                continue

            for param_name in params.keys():
                if hasattr(self.__class__, param_name):
                    continue

                def make_property(s=section, p=param_name):
                    @property
                    def _prop(self):
                        return self._config.get(s, {}).get(p)

                    return _prop

                setattr(self.__class__, param_name, make_property())

    @property
    def import_dir(self) -> Path:
        val = self._config.get("io", {}).get("import_dir")
        if val is None:
            raise KeyError("import_dir not found in configuration")
        return Path(val)

    @property
    def output_dir(self) -> Path:
        val = self._config.get("io", {}).get("output_dir")
        if val is None:
            raise KeyError("output_dir not found in configuration")
        return Path(val)

# class ConfigParser:
#     """
#     A class to parse and validate YAML configuration files
#     with property-based access.
#     """

#     def __init__(self):
#         self._config: Dict[str, Any] = {}

#         # Define required configuration keys
#         self._required_keys = {
#             "sumspecies": ["rt_tolerance", "mz_tolerance"],
#             "headgroup": ["hg_tolerance", "percentile"],
#             "sn_position": ["sn_tolerance"],
#             "db_position": ["db_tolerance"],
#             "io": ["import_dir", "output_dir"],
#         }

#         # Define optional parameters with their defaults
#         self._optional_params = {
#             "io": {"write_results": True},
#             "sumspecies": {"median_factor": 0.1},
#             "headgroup": {"percentage_headgroups": 0.3},
#             "process": {
#                 "show_max": 5,
#                 "combine_spectra": False,
#                 "show_progress": True,
#                 "do_parallel": False,
#                 "number_of_cpu": 1,
#             },
#         }

#     def parse(self, config_file: str) -> None:
#         """
#         Parse and validate a YAML configuration file.

#         Args:
#             config_file (str): Path to the YAML configuration file.
#         """
#         try:
#             logger.debug(f"Attempting to load configuration file: {config_file}")
#             with open(config_file, "r") as f:
#                 print(f)

#                 self._config = yaml.safe_load(f)
#                 print(self._config)

#                 self._validate_config()
#                 self._set_defaults()

#         except FileNotFoundError:
#             logger.error(f"Configuration file {config_file} not found.")
#             raise
#         except yaml.YAMLError as e:
#             logger.error(f"Error parsing YAML file {config_file}: {e}")
#             raise
#         except KeyError as e:
#             logger.error(f"Configuration validation error: {e}")
#             raise

#     def _validate_config(self) -> None:
#         """Validate that the config contains all required sections and parameters."""
#         for section, keys in self._required_keys.items():
#             if section not in self._config:
#                 raise KeyError(f"Missing section: {section}")
#             for key in keys:
#                 if key not in self._config[section]:
#                     raise KeyError(f"Missing required parameter '{key}' in section '{section}'")

#     def _set_defaults(self) -> None:
#         """Set default values for optional parameters if they're not provided."""
#         for section, params in self._optional_params.items():
#             if section not in self._config:
#                 self._config[section] = {}
#             for key, default in params.items():
#                 if key not in self._config[section]:
#                     # logger.info(
#                     #     f"Optional parameter '{key}' in section '{section}' not provided. "
#                     #     f"Setting to default: {default}"
#                     # )
#                     self._config[section][key] = default

#     # Property accessors for configuration sections
#     @property
#     def io(self) -> Dict[str, Any]:
#         """Access the 'io' section of the configuration."""
#         return self._config.get("io", {})

#     @property
#     def sumspecies(self) -> Dict[str, Any]:
#         """Access the 'sumspecies' section of the configuration."""
#         return self._config.get("sumspecies", {})

#     @property
#     def headgroup(self) -> Dict[str, Any]:
#         """Access the 'headgroup' section of the configuration."""
#         return self._config.get("headgroup", {})

#     @property
#     def sn_position(self) -> Dict[str, Any]:
#         """Access the 'sn_position' section of the configuration."""
#         return self._config.get("sn_position", {})

#     @property
#     def db_position(self) -> Dict[str, Any]:
#         """Access the 'db_position' section of the configuration."""
#         return self._config.get("db_position", {})

#     @property
#     def process(self) -> Dict[str, Any]:
#         """Access the 'process' section of the configuration."""
#         return self._config.get("process", {})

#     # Specific property accessors for commonly used values
#     @property
#     def import_dir(self) -> str:
#         """Get the import directory path."""
#         return Path(self.io.get("import_dir"))

#     @property
#     def output_dir(self) -> str:
#         """Get the output directory path."""
#         return Path(self.io.get("output_dir"))

#     @property
#     def write_results(self) -> bool:
#         """Get whether to write results."""
#         return self.io.get("write_results", True)

#     @property
#     def rt_tolerance(self) -> float:
#         """Get the retention time tolerance."""
#         return self.sumspecies.get("rt_tolerance")

#     @property
#     def mz_tolerance(self) -> float:
#     """Get the m/z tolerance."""
#     return self.sumspecies.get("mz_tolerance")

    # @property
    # def do_parallel(self) -> bool:
    #     """Get whether to process in parallel."""
    #     return self.process.get("do_parallel", False)

    # @property
    # def number_of_cpu(self) -> int:
    #     """Get the number of CPUs to use."""
    #     return self.process.get("number_of_cpu", 1)

    # @property
    # def median_factor(self) -> int:
    #     """Define median factor, default is 2"""
    #     return self.sumspecies.get("median_factor")

    # @property
    # def combine_spectra(self) -> bool:
    #     return self.process.get("combine_spectra")

    # def get(self, section: str, key: str, default: Any = None) -> Any:
    #     """
    #     Get a configuration value with optional default.

    #     Args:
    #         section (str): The configuration section.
    #         key (str): The key within the section.
    #         default (Any): Default value if key doesn't exist.

    #     Returns:
    #         Any: The configuration value or default.
    #     """
    #     return self._config.get(section, {}).get(key, default)
