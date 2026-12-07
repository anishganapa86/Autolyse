import builtins
import hashlib
import json
import os
import platform
import subprocess
import sys
import time

from matplotlib.figure import Figure

SUFFIX = ".provenance.json"
MAX_POINTS = 4000

_state = {"installed": False, "reads": {}, "orig_open": None, "orig_savefig": None}


def _under_cwd(path):
    root = os.getcwd()
    try:
        return os.path.commonpath([root, path]) == root
    except ValueError:
        return False


def _tracked_open(file, mode="r", *args, **kwargs):
    handle = _state["orig_open"](file, mode, *args, **kwargs)
    if isinstance(file, (str, os.PathLike)) and isinstance(mode, str):
        if not any(c in mode for c in "wax+"):
            path = os.path.abspath(os.fspath(file))
            if _under_cwd(path) and "__pycache__" not in path and os.path.isfile(path):
                _state["reads"][path] = True
    return handle


def _sha256(path):
    digest = hashlib.sha256()
    with _state["orig_open"](path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _git(*args):
    try:
        out = subprocess.run(["git", "--no-optional-locks"] + list(args), capture_output=True,
                             text=True, timeout=10)
        return out.stdout.strip() if out.returncode == 0 else None
    except Exception:
        return None


def _num(value):
    try:
        return round(float(value), 6)
    except (TypeError, ValueError):
        return None


def _series(values):
    out = [_num(v) for v in list(values)[:MAX_POINTS]]
    return out


def _axis_record(ax):
    rec = {
        "title": ax.get_title(loc="left") or ax.get_title(),
        "xlabel": ax.get_xlabel(),
        "ylabel": ax.get_ylabel(),
        "xlim": [_num(v) for v in ax.get_xlim()],
        "ylim": [_num(v) for v in ax.get_ylim()],
        "texts": [t.get_text() for t in ax.texts if t.get_text()],
        "lines": [],
        "rectangles": [],
        "points": [],
    }
    for line in ax.lines:
        x, y = line.get_xdata(orig=False), line.get_ydata(orig=False)
        rec["lines"].append({"label": line.get_label(), "n": int(len(x)),
                             "x": _series(x), "y": _series(y)})
    for patch in ax.patches:
        if hasattr(patch, "get_width") and hasattr(patch, "get_height"):
            rec["rectangles"].append([_num(patch.get_x()), _num(patch.get_y()),
                                      _num(patch.get_width()), _num(patch.get_height())])
    for coll in ax.collections:
        try:
            offsets = coll.get_offsets()
            if len(offsets):
                rec["points"].append({"n": int(len(offsets)),
                                      "x": _series(offsets[:, 0]), "y": _series(offsets[:, 1])})
        except Exception:
            continue
    rec["rectangles"] = rec["rectangles"][:MAX_POINTS]
    return rec


def _count_values(axes):
    total = 0
    for a in axes:
        total += sum(l["n"] for l in a["lines"]) + len(a["rectangles"]) + sum(p["n"] for p in a["points"])
    return total


def write_sidecar(fig, saved_path):
    stem = os.path.splitext(saved_path)[0]
    out = stem + SUFFIX
    script = os.path.relpath(os.path.abspath(sys.argv[0])) if sys.argv and sys.argv[0] else None
    axes = [_axis_record(a) for a in fig.axes]
    inputs = []
    for path in sorted(_state["reads"]):
        try:
            inputs.append({"path": os.path.relpath(path), "bytes": os.path.getsize(path),
                           "sha256": _sha256(path)})
        except OSError:
            continue
    record = {
        "figure": os.path.relpath(os.path.abspath(saved_path)),
        "script": script,
        "argv": sys.argv[1:],
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_head": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain", "--", script)) if script else None,
        "python": platform.python_version(),
        "inputs_opened_best_effort": inputs,
        "figure_texts": [t.get_text() for t in fig.texts if t.get_text()],
        "size_inches": [_num(v) for v in fig.get_size_inches()],
        "axes": axes,
    }
    directory = os.path.dirname(out)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with _state["orig_open"](out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print("provenance: wrote %s (%d plotted values, %d inputs read)"
          % (out, _count_values(axes), len(inputs)))


def _savefig(self, fname, *args, **kwargs):
    result = _state["orig_savefig"](self, fname, *args, **kwargs)
    if isinstance(fname, (str, os.PathLike)):
        write_sidecar(self, os.fspath(fname))
    return result


def install():
    if _state["installed"]:
        return
    _state["installed"] = True
    _state["orig_open"] = builtins.open
    _state["orig_savefig"] = Figure.savefig
    builtins.open = _tracked_open
    Figure.savefig = _savefig
