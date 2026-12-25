"""Persistent local WebGL scene; updates send expression, not the whole embedding."""

import base64
from html import escape
import json
import hashlib
import tempfile
from pathlib import Path

import numpy as np
from PySide6.QtCore import QCoreApplication, QObject, QUrl, Signal, Slot
from PySide6.QtWebChannel import QWebChannel
from PySide6.QtWebEngineCore import QWebEnginePage
from PySide6.QtWebEngineWidgets import QWebEngineView


class CellBridge(QObject):
    frame = Signal(str)
    ready = Signal()
    rendered = Signal(int)
    failed = Signal(str)
    clicked = Signal(int, int)

    @Slot()
    def canvasReady(self):
        self.ready.emit()

    @Slot(int)
    def frameRendered(self, generation):
        self.rendered.emit(generation)

    @Slot(str)
    def renderFailed(self, message):
        self.failed.emit(message)

    @Slot(int, int)
    def cellClicked(self, index, generation):
        self.clicked.emit(index, generation)


class LocalPage(QWebEnginePage):
    def acceptNavigationRequest(self, url, navigation_type, is_main_frame):
        return url.scheme() in {"file", "qrc", "about", "data"}


SCENE_HTML = """<!doctype html><html><head>
<meta charset="utf-8">
<script src="plotly.min.js"></script>
<script src="qrc:///qtwebchannel/qwebchannel.js"></script>
<style>html,body,#cells{width:100%;height:100%;margin:0;background:white;overflow:hidden;}</style>
</head><body><div id="cells" class="js-plotly-plot"></div><script>
let scene = null;
const graph = document.getElementById('cells');
const config = {displayModeBar:false,scrollZoom:true,responsive:true,plotGlPixelRatio:1};
function decode(encoded, kind) {
  const raw = atob(encoded), bytes = new Uint8Array(raw.length);
  for (let i=0;i<raw.length;i++) bytes[i] = raw.charCodeAt(i);
  return kind === 'int' ? new Int32Array(bytes.buffer) : new Float32Array(bytes.buffer);
}
new QWebChannel(qt.webChannelTransport, function(channel) {
  const bridge = channel.objects.cells;
  bridge.frame.connect(async function(raw) {
    const frame = JSON.parse(raw);
    window.scAtelierReady = false;
    try {
      if (frame.scene) {
        scene = {id:frame.scene.id,x:decode(frame.scene.x),y:decode(frame.scene.y),
                 codes:decode(frame.scene.codes,'int')};
        scene.indices = Int32Array.from(scene.x, (_,i) => i);
      }
      const expression = frame.expression ? decode(frame.expression) : null;
      const base = {type:'scattergl',x:scene.x,y:scene.y,customdata:scene.indices,mode:'markers',
        marker:{color:expression?'#d1d1d6':scene.codes,colorscale:'Rainbow',size:frame.size,
                opacity:expression?0.35:frame.opacity},
        hovertemplate:'Cell %{customdata}<extra></extra>',hoverinfo:expression?'skip':'all'};
      const indices = [];
      if (expression) for (let i=0;i<expression.length;i++)
        if (Number.isFinite(expression[i]) && expression[i]>0) indices.push(i);
      const foreground = {type:'scattergl',mode:'markers',
        x:Float32Array.from(indices,i=>scene.x[i]),y:Float32Array.from(indices,i=>scene.y[i]),
        customdata:Int32Array.from(indices),
        marker:{color:Float32Array.from(indices,i=>expression[i]),
                colorscale:[[0,'#55bad6'],[0.5,'#0066d9'],[1,'#091c73']],cmin:0,cmax:frame.maximum,
                size:frame.size+1,opacity:frame.opacity,showscale:indices.length>0,
                colorbar:{title:{text:frame.units,font:{size:10}},thickness:18,xpad:4,tickfont:{size:11},tickformat:'.2g'}},
        hovertemplate:'Cell %{customdata}<extra></extra>'};
      const layout = {title:{text:frame.title,font:{size:14}},paper_bgcolor:'white',plot_bgcolor:'white',
        margin:{l:12,r:96,t:40,b:12,autoexpand:false},showlegend:false,dragmode:'pan',
        xaxis:{visible:false,constrain:'domain'},yaxis:{visible:false,scaleanchor:'x',constrain:'domain'},
        annotations:frame.groups, uirevision:String(scene.id),datarevision:frame.generation};
      await Plotly.react(graph,[base,foreground],layout,config);
      if (!graph.scAtelierClickBound) {
        graph.on('plotly_click', function(event) {
          if (event.points.length) bridge.cellClicked(Number(event.points[0].customdata),window.scAtelierGeneration);
        });
        graph.scAtelierClickBound = true;
      }
      window.scAtelierGeneration = frame.generation;
      window.scAtelierReady = true;
      bridge.frameRendered(frame.generation);
    } catch(error) { bridge.renderFailed(String(error)); }
  });
  bridge.canvasReady();
});
</script></body></html>"""


class WebGLScatter(QWebEngineView):
    cell_clicked = Signal(int)
    render_complete = Signal(int)
    render_error = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setPage(LocalPage(self))
        self._directory = tempfile.TemporaryDirectory(prefix="scatelier-view-")
        self._channel = QWebChannel(self.page())
        self._bridge = CellBridge(self)
        self._bridge.clicked.connect(self._on_cell_clicked)
        self._bridge.ready.connect(self._on_ready)
        self._bridge.rendered.connect(self._on_rendered)
        self._bridge.failed.connect(self._on_failed)
        self._channel.registerObject("cells", self._bridge)
        self.page().setWebChannel(self._channel)
        self._generation = 0
        self._scene_id = 0
        self._scene_refs = None
        self._scene_signature = None
        self._scene = None
        self._sent_scene = None
        self._pending = None
        self._inflight = None
        self._ready = False
        self._load_requested = False
        self.last_point_count = 0
        self.last_rendered_generation = 0
        self.last_payload_bytes = 0
        self.page_load_count = 0
        self.loadStarted.connect(self._on_page_load)
        QCoreApplication.instance().aboutToQuit.connect(self.deleteLater)

    def _on_page_load(self):
        self.page_load_count += 1

    @staticmethod
    def _encode(vector, dtype="<f4"):
        return base64.b64encode(np.asarray(vector, dtype=dtype).tobytes()).decode("ascii")

    @staticmethod
    def _fingerprint(coords, labels):
        digest = hashlib.blake2b(digest_size=16)
        for array in (coords, labels):
            values = np.ascontiguousarray(array)
            if values.dtype.hasobject:
                values = values.astype(str)
            digest.update(memoryview(values).cast("B"))
        return digest.digest()

    def render_cells(self, coords, labels, expression=None, title="", *, point_size=3, opacity=None,
                     units="", group_names=None):
        signature = self._fingerprint(coords, labels)
        if expression is not None and np.asarray(expression).shape != (len(coords),):
            raise ValueError("Expression must have one value per cell.")
        if self._scene_refs is None or coords is not self._scene_refs[0] or labels is not self._scene_refs[1] or signature != self._scene_signature:
            points = np.asarray(coords, dtype=np.float32)
            if points.ndim != 2 or points.shape[1] < 2 or len(points) != len(labels):
                raise ValueError("Embedding coordinates and labels must describe the same cells.")
            self._scene_id += 1
            self._scene_refs = (coords, labels)
            self._scene_signature = signature
            _, codes = np.unique(labels, return_inverse=True)
            self._scene = {"id": self._scene_id, "x": self._encode(points[:, 0]),
                           "y": self._encode(points[:, 1]), "codes": self._encode(codes, "<i4")}
            self.last_point_count = len(points)
            self._centres = []
            if codes.size and codes.max() < 60:
                valid = np.isfinite(points[:, :2]).all(axis=1)
                count = np.bincount(codes[valid])
                sums = [np.bincount(codes[valid], weights=points[valid, i]) for i in (0, 1)]
                self._centres = [(i, float(sums[0][i]/n), float(sums[1][i]/n))
                                 for i, n in enumerate(count) if n]
        groups = []
        if group_names is not None:
            groups = [dict(x=x, y=y, text=escape(str(group_names[i])), showarrow=False,
                           yshift=12, bgcolor="white", bordercolor="#748297", borderpad=2)
                      for i, x, y in self._centres if i < len(group_names)]
        maximum = 1.
        if expression is not None:
            maximum = float(np.max(expression, where=np.isfinite(expression), initial=0)) or 1.
        self._generation += 1
        self._pending = {"generation": self._generation, "title": escape(str(title)),
                         "units": escape(units), "maximum": maximum, "groups": groups,
                         "expression": self._encode(expression) if expression is not None else None,
                         "size": point_size, "opacity": opacity if opacity is not None else (.95 if expression is not None else .75),
                         "scene_id": self._scene_id}
        if not self._load_requested:
            from plotly.offline import get_plotlyjs

            self._load_requested = True
            root = Path(self._directory.name)
            (root / "plotly.min.js").write_text(get_plotlyjs(), encoding="utf-8")
            page = root / "cells.html"
            page.write_text(SCENE_HTML, encoding="utf-8")
            self.load(QUrl.fromLocalFile(str(page)))
        self._flush()

    def change_view(self, scale):
        """Adjust the visible axes without resending any cell data."""
        self.page().runJavaScript("""
            (() => {
              if (!window.scAtelierReady) return;
              const scale = """ + json.dumps(scale) + """;
              const update = {};
              for (const axis of ['xaxis', 'yaxis']) {
                if (scale === null) {
                  update[axis + '.autorange'] = true;
                } else {
                  const range = graph._fullLayout[axis].range;
                  const center = (range[0] + range[1]) / 2;
                  update[axis + '.range'] = range.map(value => center + (value - center) * scale);
                  update[axis + '.autorange'] = false;
                }
              }
              Plotly.relayout(graph, update);
            })();
        """)

    def _on_ready(self):
        self._ready = True
        self._flush()

    def _flush(self):
        if not self._ready or self._inflight is not None or self._pending is None:
            return
        frame, self._pending = self._pending, None
        scene_id = frame.pop("scene_id")
        if scene_id != self._sent_scene:
            frame["scene"] = self._scene
        self._inflight = (frame["generation"], scene_id)
        raw = json.dumps(frame, separators=(",", ":"))
        self.last_payload_bytes = len(raw.encode("utf-8"))
        self._bridge.frame.emit(raw)

    def _on_rendered(self, generation):
        if self._inflight is None or generation != self._inflight[0]:
            return
        self._sent_scene = self._inflight[1]
        self._inflight = None
        self.last_rendered_generation = generation
        self.render_complete.emit(generation)
        self._flush()

    def _on_failed(self, message):
        self._inflight = None
        self._sent_scene = None
        self.render_error.emit(message)
        self._flush()

    def _on_cell_clicked(self, index, generation):
        if generation == self.last_rendered_generation == self._generation:
            self.cell_clicked.emit(index)
