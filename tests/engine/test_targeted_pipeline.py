"""Target execution excludes unrelated branches and unknown targets are errors."""

import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.pipeline import Pipeline
from scatelier.engine.base import BaseModule, StepResult


class Module(BaseModule):
    def __init__(self, name, dependencies=()):
        self.module_id = name
        self.dependencies = list(dependencies)

    def parameters(self):
        return {}

    def run(self, **kwargs):
        return StepResult.ok()


def test_target_executes_only_ancestors():
    pipeline = Pipeline([Module("load"), Module("unrelated", ["load"]), Module("target", ["load"])], AnalysisContext())
    assert list(pipeline.execute(target="target")) == ["load", "target"]
    assert not pipeline.context.is_complete("unrelated")


def test_unknown_target_cannot_accidentally_execute_everything():
    pipeline = Pipeline([Module("load")], AnalysisContext())
    with pytest.raises(ValueError, match="Unknown target"):
        pipeline.execute(target="typo")
    assert not pipeline.context.completed_steps
