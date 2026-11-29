"""Every public Python binding must have a docstring (issue #2).

Walks the compiled module: module-level functions, classes, their methods and
properties, and the materials submodule. An item fails if its __doc__ is empty
or holds only the signature line(s) pybind11 generates. Enum classes are
checked, but their pybind11-generated __init__ and `value` are not.

Run:  python tests/python/check_docstrings.py
Plain asserts, no pytest needed. Exits non-zero and lists every missing item.
"""
import inspect
import sys

from celeris import _celeris


def has_text(obj) -> bool:
    """True if __doc__ holds more than pybind11's generated signature lines."""
    doc = (getattr(obj, "__doc__", None) or "").strip()
    name = getattr(obj, "__name__", "")
    for line in doc.splitlines():
        t = line.strip()
        if not t or t == "Overloaded function.":
            continue
        if t.startswith(name + "(") or (t[:1].isdigit() and ". " + name + "(" in t[:8 + len(name)]):
            continue
        return True
    return False


def is_enum(cls) -> bool:
    return hasattr(cls, "__members__")


def check_class(cls, prefix: str, missing: list) -> None:
    if not has_text(cls):
        missing.append(f"{prefix} (class)")
    for name, member in vars(cls).items():
        if name.startswith("_") and name != "__init__":
            continue
        if is_enum(cls) and name in ("__init__", "value", "name"):
            continue
        if isinstance(member, property):
            if not (member.__doc__ or "").strip():
                missing.append(f"{prefix}.{name} (property)")
        elif isinstance(member, staticmethod):
            if not has_text(member.__func__):
                missing.append(f"{prefix}.{name} (static method)")
        elif callable(member) and not isinstance(member, type):
            if not has_text(member):
                missing.append(f"{prefix}.{name} (method)")


def check_module(mod, prefix: str, missing: list) -> None:
    for name, obj in vars(mod).items():
        if name.startswith("_"):
            continue
        if inspect.ismodule(obj):
            if obj.__name__.startswith("celeris"):
                check_module(obj, f"{prefix}{name}.", missing)
        elif isinstance(obj, type):
            check_class(obj, prefix + name, missing)
        elif callable(obj) and not has_text(obj):
            missing.append(f"{prefix}{name} (function)")


missing: list = []
check_module(_celeris, "", missing)
if missing:
    print(f"{len(missing)} bindings have no docstring:")
    print("\n".join("  " + m for m in missing))
    sys.exit(1)
print("all bindings documented")
