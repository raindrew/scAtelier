"""Localize static plot text only, preserving study identifiers and gene symbols."""

from functools import lru_cache

from scatelier.engine.shared.i18n import get_language, t


@lru_cache(maxsize=1)
def _font():
    from matplotlib.font_manager import fontManager
    available = {f.name for f in fontManager.ttflist}
    return next((name for name in ("PingFang SC", "Hiragino Sans GB", "Noto Sans CJK SC",
                                    "Noto Sans CJK JP", "Microsoft YaHei", "Arial Unicode MS")
                 if name in available), None)


def plot_fonts():
    fallback = _font()
    return ["DejaVu Sans", fallback] if fallback else ["DejaVu Sans"]


def localize_figure(figure, *, legends=False, titles=True):
    if get_language() != "zh" or not _font():
        return
    for axis in figure.axes:
        labels = [axis.xaxis.label, axis.yaxis.label]
        if titles:
            labels.append(axis.title)
        if legends and axis.get_legend() is not None:
            labels.extend(axis.get_legend().get_texts())
        for label in labels:
            key = label.get_text()
            translated = t(key)
            if key.startswith("Threshold: "):
                translated = t("Threshold") + key[len("Threshold"):]
            if key != translated:
                label.set_fontfamily(_font())
                label.set_text(translated)


def figure_label(label, key, suffix=""):
    if get_language() == "zh" and _font():
        label.set_fontfamily(_font())
        key = t(key)
    label.set_text(key + suffix)
