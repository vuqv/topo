"""Sphinx role ``:srcline:``: file and line range of a Python object, read at build time.

``:srcline:`topo.utils.nonbonded.apply_disorder``` renders as
``topo/utils/nonbonded.py:<first>-<last>`` for the source tree the documentation is
built from, so a page can point at code without a hard-coded line number. A name
that cannot be imported gives a build warning.
"""
import importlib
import inspect
import os

from docutils import nodes
from sphinx.util.docutils import SphinxRole


def locate(dotted):
    """Return the object named by a dotted path (module, class, function or method)."""
    parts = dotted.split(".")
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:i]))
        except ImportError:
            continue
        for name in parts[i:]:
            obj = getattr(obj, name)
        return obj
    raise ImportError(f"no importable module in {dotted!r}")


def source_span(dotted, root):
    """Return ``(path relative to root, first line, last line)`` of the object."""
    obj = inspect.unwrap(locate(dotted))
    lines, first = inspect.getsourcelines(obj)
    path = os.path.relpath(inspect.getsourcefile(obj), root)
    return path.replace(os.sep, "/"), first, first + len(lines) - 1


class SrcLineRole(SphinxRole):
    """``:srcline:`package.module.object``` -> ``path/to/module.py:first-last``."""

    def run(self):
        root = os.path.dirname(os.path.abspath(str(self.env.srcdir)))   # repository root
        try:
            path, first, last = source_span(self.text.strip(), root)
        except Exception as exc:  # unknown name, no source: warn, keep the build going
            msg = self.inliner.reporter.warning(
                f"srcline: cannot locate {self.text!r}: {exc}", line=self.lineno)
            return [self.inliner.problematic(self.rawtext, self.rawtext, msg)], [msg]
        # Re-read the page when the source file changes (incremental builds).
        self.env.note_dependency(os.path.join(root, path))
        label = f"{path}:{first}\u2013{last}"
        return [nodes.literal(label, label, classes=["srcline"])], []


def setup(app):
    app.add_role("srcline", SrcLineRole())
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
