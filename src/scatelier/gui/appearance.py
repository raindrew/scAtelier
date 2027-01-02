"""scAtelier's refracted control surfaces, not Apple's native Liquid Glass."""

from dataclasses import dataclass
from functools import lru_cache
import sys

from PySide6.QtCore import Qt, QRectF, QPoint
from PySide6.QtGui import QColor, QFontDatabase, QPainter, QPainterPath, QLinearGradient, QPalette, QPen, QPixmap
from PySide6.QtWidgets import QApplication, QFrame, QWidget


@dataclass(frozen=True)
class DisplayPreferences:
    reduce_transparency: bool = False
    increase_contrast: bool = False


@lru_cache(maxsize=1)
def system_display_preferences():
    """Read Cocoa accessibility flags without changing the user's preferences."""
    if sys.platform != "darwin":
        return DisplayPreferences(reduce_transparency=True)
    try:
        import ctypes
        ctypes.CDLL("/System/Library/Frameworks/AppKit.framework/AppKit")
        objc = ctypes.CDLL("/usr/lib/libobjc.A.dylib")
        objc.objc_getClass.argtypes, objc.objc_getClass.restype = [ctypes.c_char_p], ctypes.c_void_p
        objc.sel_registerName.argtypes, objc.sel_registerName.restype = [ctypes.c_char_p], ctypes.c_void_p
        send = ctypes.CFUNCTYPE(ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p)(("objc_msgSend", objc))
        flag = ctypes.CFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p)(("objc_msgSend", objc))
        workspace = send(objc.objc_getClass(b"NSWorkspace"), objc.sel_registerName(b"sharedWorkspace"))
        return DisplayPreferences(
            reduce_transparency=flag(workspace, objc.sel_registerName(b"accessibilityDisplayShouldReduceTransparency")),
            increase_contrast=flag(workspace, objc.sel_registerName(b"accessibilityDisplayShouldIncreaseContrast")))
    except (OSError, AttributeError):
        return DisplayPreferences(reduce_transparency=True)


class WorkspaceBackground(QWidget):
    """Cache one continuous backdrop and its softened copy per window size."""

    def layers(self):
        if getattr(self, "_size", None) != self.size():
            self._size = self.size()
            self._scene = QPixmap(self.size())
            p = QPainter(self._scene)
            p.setRenderHint(QPainter.Antialiasing)
            p.scale(self.width() / 1400, self.height() / 900)
            base = QLinearGradient(70, 0, 1340, 815)
            for pos, color in ((0, "#bde7ff"), (.26, "#7fb7fa"), (.58, "#c7f4ef"), (1, "#84bef8")):
                base.setColorAt(pos, QColor(color))
            p.fillRect(0, 0, 1400, 900, base)

            def band(start, curves, colors):
                path = QPainterPath()
                path.moveTo(-20, start)
                for curve in curves:
                    path.cubicTo(*curve)
                path.lineTo(1420, 930)
                path.lineTo(-20, 930)
                path.closeSubpath()
                paint = QLinearGradient(0, start, 1400, curves[-1][-1])
                for pos, color in colors:
                    paint.setColorAt(pos, QColor(color))
                p.fillPath(path, paint)
                p.setPen(QPen(QColor(255, 255, 255, 95), 1.8))
                p.drawPath(path)

            band(155, [(430, 230, 315, -140, 782, 25), (960, 90, 1180, 260, 1420, 42)],
                 [(0, "#79b3fc"), (.25, "#c2dfff"), (.6, "#e2fcff"), (1, "#52cfcc")])
            band(350, [(270, 246, 290, 14, 662, 120), (984, 227, 1240, 422, 1420, 186)],
                 [(0, "#8baff1"), (.19, "#95e0f3"), (.79, "#5fd7cb"), (1, "#98eef1")])
            band(415, [(250, 358, 263, 88, 628, 204), (1014, 334, 1200, 586, 1420, 292)],
                 [(0, "#f3bbc8"), (.16, "#c0bdef"), (.55, "#cfedff"), (1, "#8aadf5")])
            band(720, [(400, 420, 546, 728, 866, 680), (1090, 641, 1240, 458, 1420, 540)],
                 [(0, "#83dbe4"), (.32, "#93bdf8"), (.63, "#c4e9ff"), (1, "#d4c1ed")])
            band(892, [(240, 645, 495, 976, 793, 828), (1014, 718, 1300, 852, 1420, 650)],
                 [(0, "#69b3ec"), (.34, "#a8f1e9"), (.71, "#69d4e5"), (1, "#88abf0")])
            p.end()
            self._frost = self._scene.scaled(max(1, self.width() // 16), max(1, self.height() // 16),
                                              Qt.IgnoreAspectRatio, Qt.SmoothTransformation)
        return self._scene, self._frost

    def paintEvent(self, event):
        painter = QPainter(self)
        if self.property("solid"):
            painter.fillRect(self.rect(), QColor("#e7eef5"))
            return
        painter.drawPixmap(0, 0, self.layers()[0])
        painter.setRenderHint(QPainter.Antialiasing)
        for panel in self.findChildren(GlassSurface):
            if not panel.isVisible():
                continue
            rect = QRectF(panel.geometry())
            rect.moveTopLeft(panel.mapTo(self, QPoint(0, 0)))
            painter.setBrush(Qt.NoBrush)
            for spread, alpha in ((2, 19), (4, 12), (7, 6)):
                painter.setPen(QPen(QColor(21, 65, 121, alpha), spread * 2))
                painter.drawRoundedRect(rect.translated(0, 2), 20, 20)


class GlassSurface(QFrame):
    """Sample the shared backdrop at a different magnification along the rim."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._solid = True
        self.setAttribute(Qt.WA_StyledBackground, False)

    def set_solid(self, enabled):
        self._solid = bool(enabled)
        self.update()

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHints(QPainter.Antialiasing | QPainter.SmoothPixmapTransform)
        rect = QRectF(self.rect()).adjusted(1, 1, -1, -1)
        parent = self.parentWidget()
        while parent and not isinstance(parent, WorkspaceBackground):
            parent = parent.parentWidget()
        if self._solid or parent is None:
            p.setBrush(QColor("#f4f7fb"))
            p.setPen(QPen(QColor("#c3cfdd"), 1.2))
            p.drawRoundedRect(rect, 18, 18)
            return
        scene, frost = parent.layers()
        origin = self.mapTo(parent, QPoint(0, 0))
        source = rect.translated(origin)
        # A narrow clear rim and inset blurred body bend the same underlying bands.
        radius = min(22, rect.height() / 2)
        for inset, layer, offset in ((0, scene, 8), (2.5, frost, 3)):
            p.save()
            path = QPainterPath()
            path.addRoundedRect(rect.adjusted(inset, inset, -inset, -inset), radius-inset, radius-inset)
            p.setClipPath(path)
            sx, sy = layer.width() / scene.width(), layer.height() / scene.height()
            src = source.adjusted(offset, offset, -offset, -offset)
            p.drawPixmap(rect, layer, QRectF(src.x()*sx, src.y()*sy, src.width()*sx, src.height()*sy))
            p.restore()

        wash = QLinearGradient(rect.topLeft(), rect.bottomRight())
        for pos, alpha in ((0, 194), (.18, 122), (.48, 94), (.82, 136), (1, 89)):
            wash.setColorAt(pos, QColor(255, 255, 255, alpha))
        p.setPen(Qt.NoPen)
        p.setBrush(wash)
        p.drawRoundedRect(rect, radius, radius)
        p.setBrush(Qt.NoBrush)
        edge = QLinearGradient(rect.topLeft(), rect.bottomRight())
        for pos, color in ((0, "#ffffff"), (.32, "#b6ffffff"), (.55, "#4893b5cd"),
                           (.75, "#c0ffffff"), (1, "#ffffff")):
            edge.setColorAt(pos, QColor(color))
        p.setPen(QPen(edge, 1.8))
        p.drawRoundedRect(rect, radius, radius)
        for inset, opacity in ((2, 110), (4, 48), (6, 18)):
            shine = QLinearGradient(rect.topLeft(), rect.bottomLeft())
            shine.setColorAt(0, QColor(255, 255, 255, opacity))
            shine.setColorAt(.45, QColor(255, 255, 255, 10))
            shine.setColorAt(1, QColor(36, 84, 143, opacity // 4))
            p.setPen(QPen(shine, 2))
            p.drawRoundedRect(rect.adjusted(inset, inset, -inset, -inset), radius-inset, radius-inset)


STYLE = """
QMainWindow, QDialog, QListWidget { background: #ffffff; }
QWidget { color: #20242b; font-size: 13px; font-weight: 400; }
QLabel#app_title { font-size: 20px; font-weight: 700; padding: 3px 6px; }
QLabel#page_title { font-size: 22px; font-weight: 600; padding: 0; }
QLabel#workflow_tip { color: #555b65; font-size: 12px; padding: 2px 0; }
QTreeWidget#nav_tree { background: transparent; border: none; outline: 0; font-size: 13px; }
QWidget#content { background: #ffffff; border-radius: 18px; }
QWidget#inspector QLabel { color: #1d354a; }
QLabel#inspector_title, QLabel#project_title { font-size: 15px; font-weight: 600; }
QLabel#group_title { font-size: 14px; font-weight: 600; }
QLabel#subtitle { color: #475e72; font-size: 12px; }
QLabel#app_title { color: #142536; }
QLineEdit#search { border-radius: 16px; background: rgba(255,255,255,192); border: 1px solid rgba(74,107,138,42); }
QLineEdit#search:focus { border: 1px solid #1471cf; }
QWidget#inspector QScrollArea, QScrollArea#inspector_scroll, QScrollArea#inspector_scroll QWidget#fields { background: transparent; border: none; }
QWidget#inspector QGroupBox, QWidget#inspector QGroupBox::title { background: transparent; }
QTableView { background: #ffffff; border: none; selection-background-color: #e6f1ff; selection-color: #143b68; }
QHeaderView::section { background: #f4f7fa; border: none; padding: 7px; font-weight: 600; color: #40576c; }
QSlider::groove:horizontal { height: 4px; border-radius: 2px; background: #b4c8dc; }
QSlider::sub-page:horizontal { background: #0766c9; border-radius: 2px; }
QSlider::handle:horizontal { background: #fff; width: 14px; border: 1px solid #718ea9; border-radius: 8px; margin: -6px 0; }
QStatusBar { background: #ffffff; color: #555b65; font-size: 11px; border: none; }
QMenuBar, QMenu { background: #ffffff; color: #20242b; }
QMenu { border: 1px solid #d2d8e0; padding: 4px; }
QMenu::item { padding: 6px 22px; }
QMenu::item:selected { background: #e4edfc; color: #154a91; }
QPushButton, QToolButton {
    background: #ffffff; border: 1px solid #ccd3dc; border-radius: 7px;
    padding: 6px 12px; font-weight: 500;
}
QPushButton:hover, QToolButton:hover { background: #edf2f9; border-color: #aab8ca; }
QPushButton:pressed, QToolButton:pressed { background: #dfe8f5; }
QPushButton:focus, QToolButton:focus { border: 2px solid #0b57b5; }
QToolButton:checked { background: #e4edfc; color: #154a91; border-color: #c0cfe5; }
QPushButton:disabled, QToolButton:disabled { color: #858b94; background: #f6f7f9; border-color: #e1e5eb; }
QPushButton#run_button { color: #ffffff; background: #0b57b5; border-color: #0b57b5; font-weight: 600; }
QPushButton#run_button:hover { background: #084994; }
QPushButton#run_button:pressed { background: #063c7b; }
QPushButton#run_button:disabled { color: #7b8491; background: #e9edf3; border-color: #d9dfe7; }
QToolButton#tool { padding: 0; border: 1px solid transparent; border-radius: 17px; background: transparent; }
QToolButton#tool:checked, QToolButton#tool:hover { background: rgba(255,255,255,205); border-color: rgba(110,138,167,38); }
QToolButton#tool:focus { border-color: #1471cf; }
QToolButton#disclosure { padding: 4px; background: transparent; border: 1px solid transparent; color: #164a78; }
QToolButton#disclosure:hover, QToolButton#disclosure:focus { background: rgba(255,255,255,180); border-color: #9dbddc; }
QWidget#inspector QLineEdit, QWidget#inspector QSpinBox, QWidget#inspector QDoubleSpinBox, QWidget#inspector QComboBox {
    background: rgba(255,255,255,206); padding: 5px 7px; border-radius: 8px;
}
QPushButton:checked { background: #e4edfc; color: #154a91; }
QPushButton#run_button { border-radius: 15px; background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #156bd5,stop:1 #0650ae); border: 1px solid #155db9; }
QToolButton::menu-indicator { image: none; }
QToolButton { padding: 4px; }
QGroupBox {
    background: #ffffff; border: none; border-top: 1px solid #e2e6ec;
    margin-top: 15px; padding: 16px 0 8px 0; font-weight: 600;
}
QGroupBox::title { subcontrol-origin: margin; left: 0; padding: 0 8px 0 0; background: #ffffff; }
QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox, QTextEdit, QPlainTextEdit {
    color: #20242b; background: #ffffff; border: 1px solid #ccd3dc;
    border-radius: 6px; padding: 6px 8px; selection-background-color: #0b57b5;
    selection-color: #ffffff;
}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus, QTextEdit:focus { border: 1px solid #0b57b5; }
QComboBox::drop-down { border: none; width: 24px; }
QComboBox QAbstractItemView { background: white; selection-background-color: #e4edfc; selection-color: #154a91; }
QCheckBox { spacing: 8px; }
QCheckBox::indicator { width: 16px; height: 16px; }
QTabWidget::pane { border: none; border-top: 1px solid #e2e6ec; background: white; }
QTabBar::tab { background: #f1f4f7; color: #41566d; padding: 7px 12px; border-radius: 14px; margin-left: 3px; }
QTabBar#map_modes::tab { padding: 6px 9px; min-height: 18px; font-weight: 600; }
QTabBar::tab:selected { background: #e3efff; color: #084d9c; font-weight: 600; }
QScrollBar:vertical { background: transparent; width: 10px; border: none; }
QScrollBar::handle:vertical { background: #acbbcc; border-radius: 3px; min-height: 28px; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }
QScrollBar:horizontal { background: transparent; height: 10px; border: none; }
QScrollBar::handle:hover { background: #77889d; }
QScrollBar::handle:horizontal { background: #c1c8d2; border-radius: 3px; min-width: 28px; }
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal { width: 0; }
QToolTip { color: #20242b; background: #ffffff; border: 1px solid #ccd3dc; padding: 5px; }
"""


def _install_theme(app):
    if app.style().objectName().lower() != "fusion":
        app.setStyle("Fusion")
    font = QFontDatabase.systemFont(QFontDatabase.GeneralFont)
    font.setPixelSize(13)
    font.setBold(False)
    app.setFont(font)
    palette = QPalette()
    for role, color in ((QPalette.Window, "#ffffff"), (QPalette.WindowText, "#20242b"),
        (QPalette.Base, "#ffffff"), (QPalette.AlternateBase, "#f2f4f7"), (QPalette.Text, "#20242b"),
        (QPalette.Button, "#ffffff"), (QPalette.ButtonText, "#20242b"), (QPalette.Link, "#0b57b5"),
        (QPalette.Highlight, "#0b57b5"), (QPalette.HighlightedText, "#ffffff"),
        (QPalette.ToolTipBase, "#ffffff"), (QPalette.ToolTipText, "#20242b")):
        palette.setColor(role, QColor(color))
    palette.setColor(QPalette.Disabled, QPalette.Text, QColor("#858b94"))
    palette.setColor(QPalette.Disabled, QPalette.ButtonText, QColor("#858b94"))
    app.setPalette(palette)
    app.setStyleSheet(STYLE)


def apply_appearance(window, preferences):
    app = QApplication.instance()
    if app.styleSheet() != STYLE or app.palette().color(QPalette.Window) != QColor("#ffffff"):
        _install_theme(app)
    solid = preferences.reduce_transparency or preferences.increase_contrast
    for background in window.findChildren(WorkspaceBackground):
        background.setProperty("solid", solid)
        background.update()
    for surface in window.findChildren(GlassSurface):
        surface.set_solid(solid)
