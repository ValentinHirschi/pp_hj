"""The type stubs (``pp_hj/_pp_hj.pyi``, the documentation of the Python API) against the
extension module: the same public classes, methods, properties and functions, with the
same parameters and defaults, and return annotations that name what the calls return."""

import ast
import inspect
from pathlib import Path

import pp_hj
from pp_hj import _pp_hj

STUB = Path(pp_hj.__file__).with_name("_pp_hj.pyi")
EMPTY = object()


def stub_module() -> ast.Module:
    return ast.parse(STUB.read_text())


def decorators(node: ast.FunctionDef) -> set[str]:
    return {ast.unparse(d) for d in node.decorator_list}


def stub_parameters(node: ast.FunctionDef) -> list[tuple[str, str, object]]:
    """(name, kind, default) of a stub function, without ``self``."""
    args = node.args
    positional = args.posonlyargs + args.args
    defaults = [EMPTY] * (len(positional) - len(args.defaults)) + list(args.defaults)
    out = []
    for arg, default in zip(positional, defaults):
        kind = "POSITIONAL_ONLY" if arg in args.posonlyargs else "POSITIONAL_OR_KEYWORD"
        out.append((arg.arg, kind, default))
    if args.vararg:
        out.append((args.vararg.arg, "VAR_POSITIONAL", EMPTY))
    for arg, default in zip(args.kwonlyargs, args.kw_defaults):
        out.append((arg.arg, "KEYWORD_ONLY", EMPTY if default is None else default))
    if args.kwarg:
        out.append((args.kwarg.arg, "VAR_KEYWORD", EMPTY))
    if out and out[0][0] in ("self", "cls") and "staticmethod" not in decorators(node):
        out = out[1:]
    return out


def runtime_parameters(function) -> list[tuple[str, str, object]]:
    signature = inspect.signature(function)
    return [
        (p.name, p.kind.name, EMPTY if p.default is inspect.Parameter.empty else p.default)
        for p in signature.parameters.values()
        if p.name not in ("self", "cls", "$self")
    ]


def compare(where: str, overloads: list[ast.FunctionDef], function) -> list[str]:
    problems = []
    runtime = runtime_parameters(function)
    for node in overloads:
        stub = stub_parameters(node)
        if [(n, k) for n, k, _ in stub] != [(n, k) for n, k, _ in runtime]:
            problems.append(f"{where}: stub {[(n, k) for n, k, _ in stub]} != runtime {[(n, k) for n, k, _ in runtime]}")
            continue
        for (name, _, stub_default), (_, _, runtime_default) in zip(stub, runtime):
            if stub_default is EMPTY:
                # an overload may leave out a default (``detailed: Literal[True]``)
                if runtime_default is not EMPTY and len(overloads) == 1:
                    problems.append(f"{where}({name}): the stub has no default, the module {runtime_default!r}")
                continue
            if isinstance(stub_default, ast.Constant) and stub_default.value is Ellipsis:
                continue
            value = ast.literal_eval(stub_default)
            if runtime_default is EMPTY:
                problems.append(f"{where}({name}): the stub default {value!r}, none in the module")
            elif value != runtime_default and not (len(overloads) > 1 and name == "detailed"):
                problems.append(f"{where}({name}): stub default {value!r} != module {runtime_default!r}")
    return problems


def functions_of(body) -> dict[str, list[ast.FunctionDef]]:
    out: dict[str, list[ast.FunctionDef]] = {}
    for node in body:
        if isinstance(node, ast.FunctionDef):
            out.setdefault(node.name, []).append(node)
    return out


def test_stubs_match_the_extension_module():
    module = stub_module()
    problems = []
    # Module functions.
    stub_functions = functions_of(module.body)
    runtime_functions = {
        name
        for name, value in vars(_pp_hj).items()
        if not name.startswith("_") and callable(value) and not isinstance(value, type)
    }
    if set(stub_functions) != runtime_functions:
        problems.append(f"functions: only in the stub {set(stub_functions) - runtime_functions}, "
                        f"only in the module {runtime_functions - set(stub_functions)}")
    for name in set(stub_functions) & runtime_functions:
        problems += compare(name, stub_functions[name], getattr(_pp_hj, name))
    # Classes and their members.
    stub_classes = {node.name: node for node in module.body if isinstance(node, ast.ClassDef) and not node.name.startswith("_")}
    runtime_classes = {name for name, value in vars(_pp_hj).items() if isinstance(value, type) and not name.startswith("_")}
    if set(stub_classes) != runtime_classes:
        problems.append(f"classes: only in the stub {set(stub_classes) - runtime_classes}, "
                        f"only in the module {runtime_classes - set(stub_classes)}")
    for name in set(stub_classes) & runtime_classes:
        cls = getattr(_pp_hj, name)
        members = functions_of(stub_classes[name].body)
        inherited = set()
        for base in cls.__mro__[1:]:
            inherited |= set(vars(base))
        runtime_members = {m for m in vars(cls) if not m.startswith("_") and m not in inherited}
        stub_members = {m for m in members if not m.startswith("_")}
        if stub_members != runtime_members:
            problems.append(f"{name}: only in the stub {stub_members - runtime_members}, "
                            f"only in the module {runtime_members - stub_members}")
        for member in stub_members & runtime_members:
            overloads = members[member]
            attribute = inspect.getattr_static(cls, member)
            is_property = any("property" in decorators(node) for node in overloads)
            if is_property:
                if not inspect.isdatadescriptor(attribute):
                    problems.append(f"{name}.{member}: a property in the stub, not in the module")
                continue
            if inspect.isdatadescriptor(attribute):
                problems.append(f"{name}.{member}: a method in the stub, a property in the module")
                continue
            problems += compare(f"{name}.{member}", overloads, getattr(cls, member))
        if "__init__" in members and name in ("Parameters", "QcdOptions", "Calculator"):
            problems += compare(f"{name}.__init__", members["__init__"], cls)
    assert not problems, "\n".join(problems)


def return_annotations(method: str) -> list[str]:
    calculator = next(
        node for node in stub_module().body if isinstance(node, ast.ClassDef) and node.name == "Calculator"
    )
    return [ast.unparse(node.returns) for node in functions_of(calculator.body)[method]]


def test_return_annotations_name_what_the_calls_return():
    calc = pp_hj.Calculator()
    s, t = [4.0e5], [-1.0e5]
    calls = {
        "inputs": (calc.inputs(), "Inputs"),
        "evaluate": (calc.evaluate(s=s, t=t, terms="heft2"), "Values"),
        "form_factors": (calc.form_factors("bottom", s=s, t=t), "FormFactors"),
        "qcd_form_factors": (calc.qcd_form_factors("top", s=s, t=t), "FormFactors"),
        "ggh": (calc.ggh("heft_born"), "float"),
    }
    for method, (result, expected) in calls.items():
        assert type(result).__name__ == expected, (method, type(result))
        assert any(expected in annotation for annotation in return_annotations(method)), method
    detailed = calc.evaluate(s=s, t=t, terms="heft2", detailed=True)
    assert type(detailed).__name__ == "Evaluation"
    assert "Evaluation" in return_annotations("evaluate")[1]
    ggh = calc.ggh("heft_born", detailed=True)
    keys = next(node for node in stub_module().body if isinstance(node, ast.ClassDef) and node.name == "_GgHDetailed")
    assert set(ggh) == {node.target.id for node in keys.body if isinstance(node, ast.AnnAssign)}
    assert "_GgHDetailed" in return_annotations("ggh")[1]
    # The calculator's warnings are a property (the docstrings say ``warnings``).
    assert isinstance(calc.warnings, list)
    assert "warnings()" not in STUB.read_text()
