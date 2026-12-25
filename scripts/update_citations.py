"""Refresh factual bibliographic metadata from the DOI registry; never fetch code."""

import argparse
from datetime import date
import json
from pathlib import Path
import urllib.parse
import urllib.request


DOIS = {
    "scanpy": "10.1186/s13059-017-1382-0",
    "anndata": "10.21105/joss.04371",
    "numpy": "10.1038/s41586-020-2649-2",
    "scipy": "10.1038/s41592-019-0686-2",
    "matplotlib": "10.1109/MCSE.2007.55",
    "pandas": "10.25080/Majora-92bf1922-00a",
    "leidenalg": "10.1038/s41598-019-41695-z",
    "umap-learn": "10.21105/joss.00861",
    "scrublet": "10.1016/j.cels.2018.11.005",
    "harmonypy": "10.1038/s41592-019-0619-0",
    "bbknn": "10.1093/bioinformatics/btz625",
    "celltypist": "10.1126/science.abl5197",
    "pydeseq2": "10.1093/bioinformatics/btad547",
    "deseq2": "10.1186/s13059-014-0550-8",
    "gseapy": "10.1093/bioinformatics/btac757",
    "gsea": "10.1073/pnas.0506580102",
    "decoupler": "10.1093/bioadv/vbac016",
    "aucell": "10.1038/nmeth.4463",
    "scib": "10.1038/s41592-021-01336-8",
    "liana": "10.1038/s41556-024-01469-w",
    "cellchat": "10.1038/s41596-024-01045-4",
    "sctenifoldknk": "10.1016/j.patter.2022.100434",
    "soupx": "10.1093/gigascience/giaa151",
    "dpt": "10.1038/nmeth.3971",
    "paga": "10.1186/s13059-019-1663-x",
    "cell-cycle-genes": "10.1126/science.aad0501",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = {}
    for name, doi in DOIS.items():
        url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
        request = urllib.request.Request(url, headers={"User-Agent": "scAtelier-bibliography-maintenance/1.0"})
        with urllib.request.urlopen(request, timeout=45) as response:
            record = json.load(response)["message"]
        if record["DOI"].casefold() != doi.casefold():
            raise ValueError(f"DOI registry returned a different identifier for {name}")
        records[name] = {key: record[key] for key in (
            "DOI", "title", "author", "container-title", "volume", "issue", "page",
            "article-number", "published", "published-print", "published-online", "type",
        ) if key in record}
        records[name].update(metadata_source=url, checked_on=str(date.today()))
        print(name, records[name]["title"][0], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(records, ensure_ascii=True, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
