"""scAtelier native PySide6 application entry point."""

from __future__ import annotations

import os
import sys

from scatelier import __version__
from scatelier.runtime import configure_runtime_environment

configure_runtime_environment()

from PySide6.QtWidgets import QApplication  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from scatelier.engine.shared.i18n import init_language  # noqa: E402

# Navigation labels are assembled while MainWindow is imported, so the saved
# language must be loaded first to keep the whole interface in one language.
init_language()

from scatelier.gui.main_window import MainWindow  # noqa: E402


def create_app() -> QApplication:
    """Create the Qt application and main window."""
    # Enable High DPI support
    QApplication.setHighDpiScaleFactorRoundingPolicy(
        Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
    )
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)

    app = QApplication(sys.argv)
    from PySide6.QtCore import QLibraryInfo, QTranslator
    from scatelier.engine.shared.i18n import get_language
    if get_language() == "zh":
        translator = QTranslator(app)
        if translator.load("qtbase_zh_CN", QLibraryInfo.path(QLibraryInfo.TranslationsPath)):
            app.installTranslator(translator)
            app.qt_translator = translator
    app.setApplicationName("scAtelier")
    app.setOrganizationName("scAtelier")
    app.setApplicationVersion(__version__)

    # macOS-specific settings
    if sys.platform == "darwin":
        app.setAttribute(Qt.AA_DontShowIconsInMenus, False)

    return app


def main(project=None):
    """Launch the scAtelier desktop application."""
    app = create_app()
    window = MainWindow()
    if os.environ.pop("SCATELIER_RESUME_MAXIMIZED", "") == "1":
        window.showMaximized()
    else:
        window.show()
    resume = os.environ.pop("SCATELIER_RESUME_AFTER_LANGUAGE_CHANGE", "")
    project = project or resume
    if project:
        window.open_project_folder(project)
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
