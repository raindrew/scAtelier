"""Tests for the module registry."""

import pytest
from scatelier.engine.base import BaseModule
from scatelier.engine.registry import (
    register, get_module, list_modules, clear_registry,
)


class _FakeModule(BaseModule):
    module_id = "test_fake"
    name = "Fake Module"
    category = "preprocessing"
    dependencies = []

    def parameters(self):
        return {}

    def run(self, adata, params=None, output_dir="", progress=None):
        return type("StepResult", (), {"success": True})()


def test_register():
    clear_registry()

    @register
    class TestModule(_FakeModule):
        module_id = "test_register_1"
        name = "Test 1"

    assert get_module("test_register_1") is not None
    assert get_module("test_register_1").name == "Test 1"


def test_list_modules_by_category():
    clear_registry()

    @register
    class TestCat1(_FakeModule):
        module_id = "test_cat_a"
        category = "io"

    @register
    class TestCat2(_FakeModule):
        module_id = "test_cat_b"
        category = "preprocessing"

    io_mods = list_modules("io")
    assert len(io_mods) == 1
    assert io_mods[0].module_id == "test_cat_a"


def test_missing_module():
    clear_registry()
    assert get_module("nonexistent") is None


def test_module_with_missing_id():
    clear_registry()
    with pytest.raises(ValueError, match="module_id"):
        @register
        class BadModule(BaseModule):
            pass
