"""Every note and error of the manual tools has its Spanish text."""

import ast
import inspect

import numpy as np
import pytest

from particert import cellpose_click, grains, manual, points, threshold
from particert.manual_es import spanish

TOOLS = (manual, points, threshold, grains, cellpose_click)


def _sample(node, module):
    """The text a node builds, with 7 in place of numbers."""
    if isinstance(node, ast.Constant):
        return node.value if isinstance(node.value, str) else "7"
    if isinstance(node, ast.JoinedStr):
        return "".join(_sample(v, module) for v in node.values)
    if isinstance(node, ast.FormattedValue):
        return _sample(node.value, module)
    if isinstance(node, ast.IfExp):
        return "7"
    if isinstance(node, (ast.Name, ast.Attribute)):
        v = getattr(module, node.id, None) if isinstance(node, ast.Name) else getattr(manual, node.attr, None)
        return v if isinstance(v, str) else "7"
    return "7"


def _texts():
    for module in TOOLS:
        for n in ast.walk(ast.parse(inspect.getsource(module))):
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "append" \
                    and isinstance(n.func.value, ast.Name) and n.func.value.id == "warnings":
                yield _sample(n.args[0], module)
            elif isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) and n.exc.args:
                yield _sample(n.exc.args[0], module)
            elif isinstance(n, ast.Return) and isinstance(n.value, ast.Constant) and " " in str(n.value.value):
                yield n.value.value  # why a point could not be outlined


def test_every_text_has_a_translation():
    texts = [t for t in _texts() if t != "7"]
    assert len(texts) > 45
    assert [t for t in texts if spanish(t) is None] == []


def test_numbers_and_nested_reasons_are_kept():
    assert spanish("point (12, 34): the point is on the background; left out") == "punto (12, 34): está sobre el fondo; no se midió"
    assert spanish("the typical width is only 4.2 px: use higher magnification") == "el ancho típico es de solo 4.2 px: usa más aumento"
    assert spanish("something else") is None


def test_a_real_certificate_is_fully_translated():
    yy, xx = np.mgrid[:120, :120]
    a = np.where(np.hypot(xx - 60, yy - 60) < 20, 200.0, 40.0) + np.random.default_rng(0).normal(0, 3, (120, 120))
    lines = manual.measure_lines(a, [(38, 60, 82, 60)], 1.0)["warnings"]
    areas = manual.measure_areas(a, [(60, 60), (5, 5)], 1.0)["warnings"]
    assert manual.UNMARKED_LINE in lines
    assert all(spanish(w) for w in lines + areas)
    with pytest.raises(ValueError) as e:
        manual.measure_areas(a, [(5, 5)], 1.0)
    assert spanish(str(e.value))
