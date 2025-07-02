import json
import logging
from pathlib import Path
from typing import Dict, List, Optional

logger = logging.getLogger(__name__)


class Adduct:
    _adducts_data: Dict[str, float] = {}
    _classes_per_adduct_data: Dict[str, List[str]] = {}

    def __init__(self, name: Optional[str] = None):
        """
        Initializes the Adduct class with optional mass and associated classes.

        :param name: The name of the adduct (e.g., '+H+', '+Na+'), optional.
        """
        self._load_data()

        self.name = name
        if self.name:
            if self.name in Adduct._adducts_data:
                self._mass = Adduct._adducts_data[self.name]
            else:
                raise ValueError(f"Adduct '{self.name}' not found in adducts.json")

            if self.name in Adduct._classes_per_adduct_data:
                self._classes_per_adduct = Adduct._classes_per_adduct_data[self.name]
            else:
                raise ValueError(
                    f"Classes for adduct '{self.name}' not found in classes_per_adduct.json"
                )
        else:
            self._mass = None
            self._classes_per_adduct = None

    @classmethod
    def _load_data(cls):
        if not cls._adducts_data or not cls._classes_per_adduct_data:
            data_path = Path(__file__).parent / "database"
            try:
                with open(data_path / "adducts.json", "r", encoding="utf-8") as f:
                    cls._adducts_data = json.load(f)

                with open(
                    data_path / "classes_per_adduct.json", "r", encoding="utf-8"
                ) as f:
                    cls._classes_per_adduct_data = json.load(f)
            except FileNotFoundError as e:
                raise FileNotFoundError(f"Error loading data files: {e}")

    @property
    def mass(self) -> float:
        if self._mass is None:
            raise ValueError("No adduct name provided during initialization.")
        return self._mass

    @property
    def classes_per_adduct(self) -> List[str]:
        if self._classes_per_adduct is None:
            raise ValueError("No adduct name provided during initialization.")
        return self._classes_per_adduct

    @classmethod
    def get_all_adducts(cls) -> List["Adduct"]:
        cls._load_data()
        return [cls(name) for name in cls._adducts_data.keys()]

    def __eq__(self, other):
        if isinstance(other, Adduct):
            return self.name == other.name
        if isinstance(other, str):
            return self.name == other
        return False

    def __hash__(self):
        return hash(self.name)

    def __str__(self) -> str:
        return self.name if self.name else "Unnamed Adduct"

    def __repr__(self) -> str:
        return self.__str__()
