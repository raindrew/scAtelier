"""Parameter definitions — typed, validated, UI-generatable."""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Any, Optional


@dataclass
class ParamDefinition:
    """Describes a single parameter: its type, range, and UI metadata.

    Used by engine for validation and by GUI for auto-generating form controls.
    """

    key: str
    label: str
    type: str = "str"  # "int" | "float" | "bool" | "str" | "choice" | "multi_choice" | "gene_list"
    default: Any = None
    min: Optional[float] = None
    max: Optional[float] = None
    choices: Optional[list[str]] = None
    help: str = ""
    advanced: bool = False  # Hidden in basic UI unless "Advanced" toggled
    placeholder: str = ""

    def validate(self, value: Any) -> Optional[str]:
        """Return an error message if value is invalid, else None."""
        if value is None:
            return None

        if self.type == "int":
            try:
                v = int(value)
                if self.min is not None and v < self.min:
                    return f"{self.label} must be ≥ {self.min}"
                if self.max is not None and v > self.max:
                    return f"{self.label} must be ≤ {self.max}"
            except (ValueError, TypeError):
                return f"{self.label} must be an integer"

        elif self.type == "float":
            try:
                v = float(value)
                if self.min is not None and v < self.min:
                    return f"{self.label} must be ≥ {self.min}"
                if self.max is not None and v > self.max:
                    return f"{self.label} must be ≤ {self.max}"
            except (ValueError, TypeError):
                return f"{self.label} must be a number"

        elif self.type == "bool":
            if not isinstance(value, bool):
                return f"{self.label} must be true/false"

        elif self.type == "choice":
            if self.choices and str(value) not in self.choices:
                return f"{self.label}: '{value}' not in {self.choices}"

        return None


class ParamSet:
    """A collection of parameter definitions with current values.

    Supports JSON serialization for project save/load and GUI forms.
    """

    def __init__(self, definitions: Optional[list[ParamDefinition]] = None):
        self._defs: dict[str, ParamDefinition] = {}
        self._values: dict[str, Any] = {}
        if definitions:
            for d in definitions:
                self.add(d)

    def add(self, definition: ParamDefinition) -> None:
        self._defs[definition.key] = definition
        if definition.default is not None:
            self._values[definition.key] = definition.default

    def get(self, key: str, default: Any = None) -> Any:
        """Get a parameter value, falling back to definition default."""
        if key in self._values:
            return self._values[key]
        if key in self._defs:
            return self._defs[key].default
        return default

    def set(self, key: str, value: Any) -> Optional[str]:
        """Set a parameter value. Returns error message if invalid."""
        if key not in self._defs:
            return f"Unknown parameter: {key}"
        err = self._defs[key].validate(value)
        if err:
            return err
        self._values[key] = value
        return None

    def update(self, values: dict[str, Any]) -> list[str]:
        """Bulk-set values. Returns list of error messages (empty = all good)."""
        errors = []
        for k, v in values.items():
            err = self.set(k, v)
            if err:
                errors.append(err)
        return errors

    def to_dict(self) -> dict[str, Any]:
        return {
            "definitions": {
                k: {
                    "key": d.key,
                    "label": d.label,
                    "type": d.type,
                    "default": d.default,
                    "min": d.min,
                    "max": d.max,
                    "choices": d.choices,
                    "help": d.help,
                    "advanced": d.advanced,
                }
                for k, d in self._defs.items()
            },
            "values": self._values,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ParamSet":
        ps = cls()
        for key, d in data.get("definitions", {}).items():
            ps.add(ParamDefinition(
                key=d["key"],
                label=d.get("label", key),
                type=d.get("type", "str"),
                default=d.get("default"),
                min=d.get("min"),
                max=d.get("max"),
                choices=d.get("choices"),
                help=d.get("help", ""),
                advanced=d.get("advanced", False),
            ))
        for k, v in data.get("values", {}).items():
            ps._values[k] = v
        return ps

    def save_json(self, path: str) -> None:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, indent=2, ensure_ascii=False)

    @classmethod
    def load_json(cls, path: str) -> "ParamSet":
        with open(path, "r", encoding="utf-8") as f:
            return cls.from_dict(json.load(f))

    def validate_all(self) -> list[str]:
        """Validate all current values. Returns list of errors."""
        errors = []
        for key in self._values:
            if key in self._defs:
                err = self._defs[key].validate(self._values[key])
                if err:
                    errors.append(err)
        return errors

    def __contains__(self, key: str) -> bool:
        return key in self._defs

    def __iter__(self):
        return iter(self._defs)

    def __len__(self) -> int:
        return len(self._defs)
