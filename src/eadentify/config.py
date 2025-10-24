import logging
from pathlib import Path
from typing import Any, Dict

import yaml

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
            "io": ["import_dir", "output_dir"],
        }

        # Optional parameters with defaults
        self._optional_params = {
            "io": {"write_results": True, "search_engine": "mzmine"},
            "sumspecies": {
                "rt_tolerance": None,
                "mz_tolerance": 0.01,
                "median_filtering": False,
                "median_factor": 0.1
                },
            "headgroup": {
                "hg_tolerance": 0.025,
                "percentile": 90,
                "percentage_headgroups": 0.3
                },
            "process": {
                "show_max": 5,
                "combine_spectra": False,
                "show_progress": True,
                "do_parallel": False,
                "number_of_cpu": 1,
            },
            "sn_position": {"sn_tolerance": 0.025},
            "db_position": {"db_tolerance": 0.025},
            "logging": {"log_level": "INFO"},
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