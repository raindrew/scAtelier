"""Exceptions for the scatelier engine."""


class ScAtelierError(Exception):
    """Base exception for all scatelier errors."""
    pass


class StepFailedError(ScAtelierError):
    """Raised when an analysis step fails."""

    def __init__(self, module_id: str, errors: list[str]):
        self.module_id = module_id
        self.errors = errors
        super().__init__(f"Step '{module_id}' failed: {'; '.join(errors)}")


class DependencyError(ScAtelierError):
    """Raised when a step's dependencies are not satisfied."""

    def __init__(self, module_id: str, missing: list[str]):
        self.module_id = module_id
        self.missing = missing
        super().__init__(
            f"Step '{module_id}' has unsatisfied dependencies: {missing}"
        )


class RSubprocessError(ScAtelierError):
    """Raised when an R subprocess fails."""

    def __init__(self, script: str, returncode: int, stderr: str):
        self.script = script
        self.returncode = returncode
        self.stderr = stderr
        # Extract meaningful lines from R's verbose error output
        lines = stderr.split("\n")
        errors = [line.strip() for line in lines if "Error" in line or "error" in line]
        detail = "; ".join(errors) if errors else stderr[-500:]
        super().__init__(f"R script '{script}' failed (rc={returncode}): {detail}")


class ConfigError(ScAtelierError):
    """Raised when configuration is invalid."""
    pass


class DataError(ScAtelierError):
    """Raised when input data is invalid or missing."""
    pass
