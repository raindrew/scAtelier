"""Download version-specific license evidence missing from installed metadata."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import tarfile
import time
import urllib.error


def download(url):
    for attempt in range(4):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "scAtelier-license-evidence/1.0"})
            with urllib.request.urlopen(request, timeout=45) as response:
                data = response.read(16 * 1024**2 + 1)
            if len(data) > 16 * 1024**2:
                raise ValueError("License-evidence download exceeds the size limit")
            return data
        except urllib.error.HTTPError as exc:
            if exc.code not in {429, 500, 502, 503, 504} or attempt == 3:
                raise
            time.sleep(2 ** attempt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    root = args.destination
    root.mkdir(parents=True, exist_ok=True)
    sources = {
        "cython": {"version": "3.2.8", "license": "Apache-2.0",
            "urls": ["https://raw.githubusercontent.com/cython/cython/3.2.8/LICENSE.txt", "https://raw.githubusercontent.com/cython/cython/3.2.8/COPYING.txt"]},
        "array-api-compat": {"version": "1.15.0", "license": "MIT",
            "urls": [], "pypi_sdist": True},
        "qt-for-python": {"version": "6.11.1", "license": "LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only",
            "packages": ["pyside6", "pyside6-addons", "pyside6-essentials", "shiboken6"],
            "urls": ["https://code.qt.io/cgit/pyside/pyside-setup.git/plain/LICENSES/" + name + "?h=v6.11.1"
                     for name in ("LGPL-3.0-only.txt", "GPL-3.0-only.txt", "GPL-2.0-only.txt", "Qt-GPL-exception-1.0.txt", "BSD-3-Clause.txt")]},
    }
    evidence = []
    for name, info in sources.items():
        entry = {key: value for key, value in info.items() if key != "urls"}
        entry.update(name=name, files=[])
        if info.get("pypi_sdist"):
            metadata_url = f"https://pypi.org/pypi/{name}/{info['version']}/json"
            release = json.loads(download(metadata_url))
            source = next(item for item in release["urls"] if item["packagetype"] == "sdist")
            raw = download(source["url"])
            if hashlib.sha256(raw).hexdigest() != source["digests"]["sha256"]:
                raise ValueError("Published source archive checksum mismatch")
            with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
                member = next(item for item in archive.getmembers() if len(Path(item.name).parts) == 2 and Path(item.name).name.upper() in {"LICENSE", "LICENSE.TXT"})
                data = archive.extractfile(member).read()
            path = Path(name) / info["version"] / "LICENSE"
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            (root / path).write_bytes(data)
            entry["files"].append({"path": path.as_posix(), "url": source["url"], "metadata_url": metadata_url,
                "source_archive_sha256": source["digests"]["sha256"], "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)})
            print(name, "LICENSE from verified source archive", len(data), flush=True)
        for url in info["urls"]:
            data = download(url)
            text = data.decode("utf-8")
            if "<html" in text.lower() or len(data) < 200:
                raise ValueError("Not a license text: " + url)
            path = Path(name) / info["version"] / url.split("/")[-1].split("?")[0]
            target = root / path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            entry["files"].append({"path": path.as_posix(), "url": url,
                                   "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)})
            print(name, path.name, len(data), flush=True)
        evidence.append(entry)
    (root / "sources.json").write_text(json.dumps({"scope": "Version-pinned upstream license texts; not an audit of bundled native components or distribution obligations.",
        "supplements": evidence}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
