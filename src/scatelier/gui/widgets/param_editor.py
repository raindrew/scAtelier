"""Dynamic parameter editor — auto-generates form from ParamDefinition."""

from typing import Any, Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QWidget, QFormLayout, QLineEdit, QLabel, QVBoxLayout,
    QCheckBox, QScrollArea, QFrame, QToolButton, QFileDialog, QSizePolicy,
)

from scatelier.engine.params import ParamDefinition
from scatelier.engine.shared.i18n import get_language, t
from scatelier.gui.help_text import param_help
from scatelier.gui.widgets.chrome import icon
from scatelier.gui.widgets.controls import (
    NoWheelComboBox, NoWheelDoubleSpinBox, NoWheelSpinBox,
)


class ParamEditor(QScrollArea):
    """Generates a scrollable form from a list of ParamDefinitions.

    Usage:
        editor = ParamEditor()
        editor.set_definitions(module.parameters())
        params = editor.get_values()
    """

    values_restored = Signal()

    def __init__(self, module_id: str = "", parent=None):
        super().__init__(parent)
        self._module_id = module_id
        self._widgets: dict[str, QWidget] = {}
        self._defs: dict[str, ParamDefinition] = {}
        self._advanced_toggle = None
        self._labels = {}
        self._hidden_keys = set()

        container = QWidget()
        container.setObjectName("fields")
        self.setObjectName("inspector_scroll")
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.viewport().setAutoFillBackground(False)
        self._layout = QFormLayout(container)
        self._layout.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self._layout.setLabelAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._layout.setContentsMargins(1, 6, 8, 10)
        self._layout.setRowWrapPolicy(QFormLayout.WrapLongRows)
        self._layout.setVerticalSpacing(10)
        self._layout.setHorizontalSpacing(8)

        self.setWidget(container)
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.NoFrame)
        container.setAutoFillBackground(False)

    def set_module_id(self, module_id: str) -> None:
        self._module_id = module_id

    def set_definitions(self, definitions: dict[str, ParamDefinition]):
        """Build the form from parameter definitions."""
        while self._layout.count():
            item = self._layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.hide()
                widget.deleteLater()
        self._widgets.clear()
        self._defs.clear()
        self._hidden_keys.clear()
        self._labels.clear()

        advanced_rows = []
        self._advanced_toggle = None
        for key, pdef in sorted(definitions.items(), key=lambda item: item[1].advanced):
            widget = self._create_widget(pdef)
            if widget:
                widget.setToolTip(self._field_help(key, pdef))
                widget.setAccessibleName(t(pdef.label))
                widget.setAccessibleDescription(self._field_help(key, pdef))
                field = self._wrap_field(key, pdef, widget)
                label = QLabel(t(pdef.label))
                label.setStyleSheet("font-weight: 500; color: #20354b;")
                label.setMinimumHeight(29)
                label.setAlignment(Qt.AlignVCenter | Qt.AlignLeft)
                label.setWordWrap(True)
                label.setToolTip(self._field_help(key, pdef))
                if pdef.advanced and self._advanced_toggle is None:
                    toggle = QToolButton()
                    toggle.setObjectName("disclosure")
                    toggle.setText(t("Advanced Options"))
                    toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
                    toggle.setArrowType(Qt.RightArrow)
                    toggle.setCheckable(True)
                    self._layout.addRow(toggle)
                    self._advanced_toggle = toggle
                if pdef.type in {"int", "float", "bool"} and label.sizeHint().width() <= 128:
                    self._layout.addRow(label, field)
                else:
                    self._layout.addRow(label)
                    self._layout.addRow(field)
                self._labels[key] = label
                if pdef.advanced:
                    label.hide()
                    field.hide()
                    advanced_rows.append((key, label, field))
                self._widgets[key] = widget
                self._defs[key] = pdef

        if self._advanced_toggle is not None:
            def show_advanced(checked):
                self._advanced_toggle.setArrowType(Qt.DownArrow if checked else Qt.RightArrow)
                for key, label, field in advanced_rows:
                    label.setVisible(checked and key not in self._hidden_keys)
                    field.setVisible(checked and key not in self._hidden_keys)
            self._advanced_toggle.toggled.connect(show_advanced)

    def set_field_visible(self, key, visible):
        if key not in self._widgets:
            return
        if visible:
            self._hidden_keys.discard(key)
        else:
            self._hidden_keys.add(key)
        if self._advanced_toggle is not None:
            self._advanced_toggle.setVisible(any(
                p.advanced and name not in self._hidden_keys for name, p in self._defs.items()
            ))
        field = self._widgets[key].parentWidget()
        label = self._labels[key]
        show = visible and (not self._defs[key].advanced or bool(self._advanced_toggle and self._advanced_toggle.isChecked()))
        field.setVisible(show)
        if label is not None:
            label.setVisible(show)

    def _wrap_field(self, key: str, pdef: ParamDefinition, widget: QWidget) -> QWidget:
        field = QWidget()
        if isinstance(widget, NoWheelComboBox):
            widget.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
        widget.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        widget.setMinimumWidth(84)
        layout = QVBoxLayout(field)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(widget)
        return field

    def help_entries(self):
        return [(t(definition.label), self._field_help(key, definition)) for key, definition in self._defs.items()]

    def _field_help(self, key: str, pdef: ParamDefinition) -> str:
        parts: list[str] = []
        custom = param_help(self._module_id, key)
        if custom:
            parts.append(custom)
        elif pdef.help:
            parts.append(t(pdef.help))
        zh = get_language() == "zh"
        if pdef.default not in (None, ""):
            default = str(pdef.default)
            if zh and isinstance(pdef.default, bool):
                default = "开" if pdef.default else "关"
            parts.append(("默认值: " if zh else "Default: ") + default)
        if pdef.min is not None or pdef.max is not None:
            low = "-inf" if pdef.min is None else pdef.min
            high = "+inf" if pdef.max is None else pdef.max
            parts.append((f"范围: {low} 到 {high}" if zh else f"Range: {low} to {high}"))
        if pdef.choices:
            parts.append(("可选项: " if zh else "Options: ") + ", ".join(map(str, pdef.choices)))
        return " · ".join(parts)

    def _create_widget(self, pdef: ParamDefinition) -> Optional[QWidget]:
        """Create the appropriate widget for a parameter type."""
        if pdef.type == "bool":
            w = QCheckBox()

            def update_text(checked: bool) -> None:
                w.setText(t("On") if checked else t("Off"))

            w.toggled.connect(update_text)
            w.setChecked(bool(pdef.default))
            update_text(w.isChecked())
            return w

        elif pdef.type == "int":
            w = NoWheelSpinBox()
            if self._module_id == "s02_qc" and pdef.key in {"max_ncount", "max_nfeature"}:
                w.setSpecialValueText(t("auto"))
            if pdef.min is not None:
                w.setMinimum(int(pdef.min))
            if pdef.max is not None:
                w.setMaximum(int(pdef.max))
            if pdef.default is not None:
                w.setValue(int(pdef.default))
            return w

        elif pdef.type == "float":
            w = NoWheelDoubleSpinBox()
            if self._module_id == "s03_doublets" and pdef.key == "score_threshold":
                w.setSpecialValueText(t("auto"))
            # Qt rounds the bounds at assignment time, not just the display.
            w.setDecimals(6)
            if pdef.min is not None:
                w.setMinimum(float(pdef.min))
            if pdef.max is not None:
                w.setMaximum(float(pdef.max))
            w.setSingleStep(0.01 if pdef.max is not None and pdef.max <= 1 else 0.1)
            if pdef.default is not None:
                w.setValue(float(pdef.default))
            return w

        elif pdef.type == "choice":
            w = NoWheelComboBox()
            if pdef.choices:
                for choice in pdef.choices:
                    w.addItem(t(str(choice)), choice)
            if pdef.default and pdef.default in (pdef.choices or []):
                w.setCurrentIndex(w.findData(pdef.default))
            return w

        else:  # str, gene_list, etc.
            w = QLineEdit()
            if pdef.default is not None:
                w.setText(str(pdef.default))
            if pdef.placeholder:
                w.setPlaceholderText(pdef.placeholder)
            if pdef.type == "gene_list":
                w.setPlaceholderText("GENE1, GENE2, ...")
            if pdef.key in {"raw_data_path", "cell_metadata", "sample_table", "gene_sets_gmt", "gmt_path"}:
                action = w.addAction(icon("FolderOpen"), QLineEdit.TrailingPosition)
                action.setToolTip(t("Browse"))

                def browse():
                    file_filter = "10X HDF5 (*.h5);;All Files (*)" if pdef.key == "raw_data_path" else "GMT (*.gmt)" if pdef.key in {"gene_sets_gmt", "gmt_path"} else "CSV (*.csv)"
                    path, _ = QFileDialog.getOpenFileName(self, t("Browse"), "", file_filter)
                    if path:
                        w.setText(path)
                action.triggered.connect(browse)
            return w

    def get_values(self) -> dict[str, Any]:
        """Collect current values from all widgets."""
        values = {}
        for key, widget in self._widgets.items():
            pdef = self._defs[key]
            if isinstance(widget, NoWheelComboBox):
                values[key] = widget.currentData()
            elif pdef.type == "bool":
                values[key] = widget.isChecked()
            elif pdef.type == "int":
                values[key] = widget.value()
            elif pdef.type == "float":
                values[key] = widget.value()
            elif pdef.type == "choice":
                values[key] = widget.currentData()
            else:
                values[key] = widget.text()
        return values

    def set_choices(self, key: str, choices: list[str], selected: str = ""):
        """Offer actual metadata values while retaining stable engine identifiers."""
        if key not in self._widgets:
            return
        old = self._widgets[key]
        current = self.get_values().get(key, "")
        if isinstance(old, NoWheelComboBox):
            combo = old
            combo.blockSignals(True)
            combo.clear()
        else:
            combo = NoWheelComboBox()
            combo.setToolTip(old.toolTip())
            combo.setAccessibleName(old.accessibleName())
            combo.setAccessibleDescription(old.accessibleDescription())
            combo.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
            combo.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
            old.parentWidget().layout().replaceWidget(old, combo)
            old.hide()
            old.deleteLater()
            self._widgets[key] = combo
        combo.addItem(t("Select..."), "")
        for choice in choices:
            combo.addItem(str(choice), str(choice))
        value = current if current in choices else selected
        combo.setCurrentIndex(max(0, combo.findData(value)))
        combo.blockSignals(False)

    def set_values(self, values: dict[str, Any]):
        """Restore persisted engine values without firing partially restored forms."""
        for key, value in values.items():
            widget = self._widgets.get(key)
            if widget is None or value is None:
                continue
            widget.blockSignals(True)
            try:
                if isinstance(widget, NoWheelComboBox):
                    widget.setCurrentIndex(max(0, widget.findData(value)))
                elif isinstance(widget, QCheckBox):
                    widget.setChecked(bool(value))
                    widget.setText(t("On") if value else t("Off"))
                elif isinstance(widget, (NoWheelSpinBox, NoWheelDoubleSpinBox)):
                    widget.setValue(value)
                else:
                    widget.setText(str(value))
            finally:
                widget.blockSignals(False)
        self.values_restored.emit()
