"""R subprocess bridge — manage R scripts, environment, and execution."""

from scatelier.engine.rbridge.manager import RManager
from scatelier.engine.rbridge.environment import check_r_environment, REQUIRED_R_PACKAGES

__all__ = ["REQUIRED_R_PACKAGES", "RManager", "check_r_environment"]
