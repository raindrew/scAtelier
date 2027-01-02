# -*- mode: python ; coding: utf-8 -*-
"""Local macOS inspection build; redistribution requires artifact review."""
import os
import runpy
import sys
import tomllib
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_submodules, copy_metadata

ROOT = Path(SPECPATH).resolve().parents[1]
SRC = ROOT / 'src'
sys.path.insert(0, str(SRC))
LICENSE_BUNDLE = Path(os.environ.get('SCATELIER_LICENSE_BUNDLE', ROOT / 'build/third_party_licenses'))
inventory_tools = runpy.run_path(str(ROOT / 'scripts/third_party_inventory.py'))
inventory = inventory_tools['verify_build_bundle'](ROOT / 'pyproject.toml', LICENSE_BUNDLE)
project_version = tomllib.loads((ROOT / 'pyproject.toml').read_text())['project']['version']
metadata_files = []
for dependency in inventory['dependencies']:
    metadata_files.extend(copy_metadata(dependency['name']))
app_data = [
    (str(ROOT / 'r_scripts'), 'r_scripts'),
    (str(SRC / 'scatelier/resources'), 'scatelier/resources'),
    (str(SRC / 'scatelier/engine/shared/atlas_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/dc2_audit_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/myeloid_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/myeloid_axis_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/label_reliability_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/endpoint_consensus_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/granulocyte_reference_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/embedding_atlas_v1.json'), 'scatelier/engine/shared'),
    (str(SRC / 'scatelier/engine/shared/sorted_v1.json'), 'scatelier/engine/shared'),
    (str(ROOT / 'LICENSE'), '.'),
    (str(ROOT / 'THIRD_PARTY_NOTICES.md'), '.'),
    (str(ROOT / 'docs/SOURCE_PROVENANCE.json'), 'docs'),
    (str(ROOT / 'docs/SOURCE_BASELINE.json'), 'docs'),
    (str(ROOT / 'docs/THIRD_PARTY_INVENTORY.json'), 'docs'),
    (str(LICENSE_BUNDLE), 'third_party_licenses'),
] + metadata_files + collect_data_files('plotly')
hidden = collect_submodules('scatelier') + [
    'PySide6.QtWebEngineWidgets', 'PySide6.QtWebEngineCore', 'PySide6.QtWebChannel',
    'matplotlib.backends.backend_qtagg', 'plotly.offline',
    'scib', 'scib.metrics', 'decoupler', 'decoupler.mt',
    'celltypist', 'scrublet', 'harmonypy', 'bbknn', 'gseapy',
    'liana', 'pydeseq2', 'scTenifold', 'openai', 'anthropic',
]
# Do not absorb unrelated optional GPU/notebook stacks from the developer's environment.
optional_stacks = {
    'torch': 'torch', 'tensorflow': 'tensorflow', 'jax': 'jax', 'jaxlib': 'jaxlib',
    'cupy': 'cupy', 'dask': 'dask', 'distributed': 'distributed',
    'IPython': 'ipython', 'jupyter': 'jupyter', 'notebook': 'notebook',
}
declared = {item['name'] for item in inventory['dependencies']}
excluded = [module for module, distribution in optional_stacks.items() if distribution not in declared]
excluded += ['PyQt5', 'PyQt6', 'PySide2', 'tkinter', 'pytest', 'sphinx']
a = Analysis(
    [str(SRC / 'scatelier_app/__main__.py')], pathex=[str(SRC)],
    binaries=[], datas=app_data, hiddenimports=sorted(set(hidden)),
    excludes=sorted(excluded),
    hooksconfig={'matplotlib': {'backends': ['QtAgg', 'Agg']}},
    module_collection_mode={
        'scanpy': 'py', 'fast_array_utils': 'py',
        'pynndescent': 'py', 'umap': 'py',
        'decoupler': 'py', 'scTenifold': 'py',
    },
)
pyz = PYZ(a.pure)
identity = os.environ.get('SCATELIER_CODESIGN_IDENTITY', '').strip() or None
if identity and not identity.startswith('Developer ID Application: '):
    raise ValueError('Expected a Developer ID Application signing identity for direct distribution.')
exe = EXE(
    pyz, a.scripts, [], exclude_binaries=True,
    codesign_identity=identity,
    name='scAtelier', debug=False, strip=False, upx=False, console=False,
)
collection = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name='scAtelier')
app = BUNDLE(
    collection, name='scAtelier.app', icon=None, bundle_identifier='com.scatelier.app',
    info_plist={
        'CFBundleDisplayName': 'scAtelier', 'CFBundleName': 'scAtelier',
        'CFBundleShortVersionString': project_version, 'CFBundleVersion': project_version,
        # The bundled Qt 6.11 bindings declare macOS 15 in their native load commands.
        'NSHighResolutionCapable': True, 'LSMinimumSystemVersion': '15.0',
    },
)
