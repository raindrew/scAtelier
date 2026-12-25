"""Plugin system — extension point for community-contributed modules."""

from abc import ABC, abstractmethod

from scatelier.engine.base import BaseModule


class AnalysisPlugin(ABC):
    """Community extension point.

    Third-party packages implement this ABC and register via
    entry points (pyproject.toml: [project.entry-points."scatelier.plugins"]).
    """

    plugin_id: str
    plugin_name: str
    version: str = "0.1.0"
    author: str = ""

    @abstractmethod
    def modules(self) -> list[BaseModule]:
        """Return module instances this plugin provides."""
        ...


def discover_plugins():
    """Discover and load all installed plugins via entry points."""
    import sys
    plugins = []

    if sys.version_info >= (3, 9):
        from importlib.metadata import entry_points
        eps = entry_points(group="scatelier.plugins")
    else:
        from importlib_metadata import entry_points
        eps = entry_points().get("scatelier.plugins", [])

    for ep in eps:
        try:
            register_fn = ep.load()
            # register_fn should call scatelier.engine.registry.register()
            # on any modules it wants to add
            if callable(register_fn):
                register_fn()
            plugins.append(ep.name)
        except Exception as e:
            import logging
            logging.warning(f"Failed to load plugin '{ep.name}': {e}")

    return plugins
