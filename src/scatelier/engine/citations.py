"""DOI-verified method references, separate from evidence that a method ran."""

from html import unescape
from html.parser import HTMLParser
from importlib.resources import files
import json


class _Text(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []

    def handle_data(self, value):
        self.parts.append(value)


def _text(value):
    parser = _Text()
    parser.feed(unescape(str(value)))
    return " ".join("".join(parser.parts).split())


def _bib(value):
    return "".join({"&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#", "{": r"\{", "}": r"\}"}.get(char, char)
                   for char in _text(value))


def registry():
    return json.loads(files("scatelier").joinpath("resources/citations.json").read_text(encoding="utf-8"))


SOFTWARE = {
    "scikit-learn": ("Scikit-learn: Machine Learning in Python", "2011", "https://jmlr.org/papers/v12/pedregosa11a.html"),
    "sctenifoldpy": ("scTenifoldpy: Python implementation of scTenifold workflows", None, "https://github.com/qwerty239qwe/scTenifoldpy"),
}
LINKED_METHODS = {"pydeseq2": ["deseq2"], "gseapy": ["gsea"], "sctenifoldpy": ["sctenifoldknk"]}


def candidate_references(installed, state=None):
    """Candidates are attributed, never asserted to be a verified methods section."""
    records = registry()
    names = {str(name).lower().replace("_", "-") for name in installed}
    selected = {name for name in names if name in records or name in SOFTWARE}
    for package, methods in LINKED_METHODS.items():
        if package in selected:
            selected.update(methods)
    steps = (state or {}).get("step_results", {})
    completed = set((state or {}).get("completed_steps", []))
    evidence = []
    for step in sorted(completed):
        result = steps.get(step, {})
        if result.get("status") in {"failed", "skipped"}:
            continue
        params = {**(state or {}).get("params", {}).get(step, {}), **result.get("params", {})}
        artifacts = result.get("artifacts", {})
        methods = []
        if step == "s02_ambient":
            methods = ["soupx"]
        elif step == "s06_cell_cycle":
            methods = ["cell-cycle-genes"]
        elif step == "s10_annotation" and artifacts.get("method", params.get("method")) in {
            "celltypist", "pbmc_reference", "rare_immune", "immune_transfer"
        }:
            methods = ["celltypist"]
            from .shared.annotation_advice import verify
            if verify(artifacts) and (fit := artifacts["reliability"].get("embedding")):
                if fit["matched"] + fit["distant"] + fit["ambiguous"]:
                    methods.append("scimilarity")
        elif step == "s11_modules" and params.get("score_method", "scanpy") == "aucell":
            methods = ["decoupler", "aucell"]
        elif step == "s16_trajectory":
            methods = [str(params.get("method", "DPT")).lower()]
        elif step == "s17_cellchat":
            methods = (["cellchat"] if artifacts.get("cellchat_done") else []) + (["liana"] if artifacts.get("liana_done") else [])
        if methods:
            selected.update(methods)
            evidence.append({"step": step, "candidate_references": methods, "basis": "saved_step_metadata"})
    return {"scope": "Candidate references for installed tools and recorded steps, not proof of execution. Review actual run provenance and resource-specific references before publication.",
            "references": sorted(selected), "step_evidence": evidence}


def generate_bibtex(installed, state=None):
    records = registry()
    entries = []
    for name in candidate_references(installed, state)["references"]:
        if name in SOFTWARE:
            title, year, url = SOFTWARE[name]
            fields = {"title": title, "url": url}
            if year:
                fields["year"] = year
            kind = "misc"
        else:
            record = records[name]
            published = record.get("published-print", record.get("published", {}))
            year = published.get("date-parts", [[None]])[0][0]
            authors = [", ".join(filter(None, (a.get("family"), a.get("given")))) or a.get("name", "") for a in record.get("author", [])]
            fields = {"title": record["title"][0], "author": " and ".join(filter(None, authors)),
                "year": year, "doi": record["DOI"], "url": "https://doi.org/" + record["DOI"]}
            for key, target in (("container-title", "journal"), ("volume", "volume"), ("issue", "number"), ("page", "pages"), ("article-number", "eid")):
                if record.get(key):
                    fields[target] = record[key][0] if isinstance(record[key], list) else record[key]
            kind = "article" if record.get("type") == "journal-article" else "misc"
        lines = [f"  {key} = {{{_bib(value)}}}" for key, value in fields.items() if value is not None and str(value)]
        entries.append(f"@{kind}{{scatelier_{name.replace('-', '_')},\n" + ",\n".join(lines) + "\n}")
    return "\n\n".join(entries)
