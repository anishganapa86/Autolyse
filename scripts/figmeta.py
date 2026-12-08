import atexit
import builtins
import hashlib
import io
import json
import os
import platform
import subprocess
import sys
import time

_real_open = builtins.open
_state = {
    "installed": False,
    "reads": [],
    "numbers": {},
    "stdout": [],
    "sidecars": {},
    "root": None,
}
MAX_INPUTS = 200
MAX_STDOUT = 600


class _Tee(io.TextIOBase):
    def __init__(self, stream):
        self.stream = stream
        self.buffer_line = ""

    def write(self, text):
        self.stream.write(text)
        self.buffer_line += text
        while "\n" in self.buffer_line:
            line, self.buffer_line = self.buffer_line.split("\n", 1)
            if len(_state["stdout"]) < MAX_STDOUT:
                _state["stdout"].append(line)
        return len(text)

    def flush(self):
        self.stream.flush()

    def isatty(self):
        return False

    @property
    def encoding(self):
        return getattr(self.stream, "encoding", "utf-8")


def _tracked_open(file, mode="r", *args, **kwargs):
    handle = _real_open(file, mode, *args, **kwargs)
    try:
        if isinstance(file, (str, os.PathLike)) and not any(c in str(mode) for c in "wax+"):
            _state["reads"].append(os.fspath(file))
    except Exception:
        pass
    return handle


def _sha256(path):
    h = hashlib.sha256()
    with _real_open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git(args):
    try:
        out = subprocess.run(["git"] + args, capture_output=True, text=True, timeout=10)
        return out.returncode, out.stdout.strip()
    except Exception:
        return None, ""


def _inputs():
    root = _state["root"] or os.getcwd()
    seen = []
    keep = set()
    candidates = list(_state["reads"]) + [a for a in sys.argv[1:] if os.path.exists(a)]
    for p in candidates:
        try:
            real = os.path.realpath(p)
        except Exception:
            continue
        if real in keep or not os.path.isfile(real):
            continue
        rel = os.path.relpath(real, root)
        if rel.startswith("..") or rel.endswith((".py", ".pyc")) or rel.startswith(".git" + os.sep):
            continue
        keep.add(real)
        seen.append((rel, real))
    rows = []
    for rel, real in seen[:MAX_INPUTS]:
        rows.append({"path": rel, "bytes": os.path.getsize(real), "sha256": _sha256(real)})
    return rows, len(seen)


def _texts(fig):
    out = []
    for t in fig.texts:
        out.append(t.get_text())
    for ax in fig.axes:
        for loc in ("left", "center", "right"):
            s = ax.get_title(loc=loc)
            if s:
                out.append(s)
        for s in (ax.get_xlabel(), ax.get_ylabel()):
            if s:
                out.append(s)
        for t in ax.texts:
            out.append(t.get_text())
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                out.append(t.get_text())
    return [s for s in out if s]


def note(key, value):
    _state["numbers"][key] = value


def _target(stem):
    primary = stem + ".json"
    if os.path.exists(primary):
        try:
            with _real_open(primary) as fh:
                if "figmeta" not in json.load(fh):
                    return stem + ".figmeta.json"
        except Exception:
            return stem + ".figmeta.json"
    return primary


def _build(entry):
    script = os.path.relpath(os.path.realpath(sys.argv[0]), _state["root"]) if sys.argv and sys.argv[0] else ""
    inputs, n_inputs = _inputs()
    rc, commit = _git(["rev-parse", "HEAD"])
    modified = None
    if script and os.path.exists(sys.argv[0]):
        rc2, _ = _git(["diff", "--quiet", "HEAD", "--", sys.argv[0]])
        modified = None if rc2 is None else rc2 != 0
    try:
        import matplotlib
        mpl = matplotlib.__version__
    except Exception:
        mpl = None
    return {
        "figmeta": 1,
        "outputs": sorted(entry["outputs"]),
        "script": script,
        "script_sha256": _sha256(sys.argv[0]) if sys.argv and os.path.exists(sys.argv[0]) else None,
        "argv": sys.argv[1:],
        "git_commit": commit if rc == 0 else None,
        "script_differs_from_commit": modified,
        "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": platform.python_version(),
        "matplotlib": mpl,
        "inputs_read": inputs,
        "inputs_total": n_inputs,
        "numbers": _state["numbers"],
        "text_on_figure": entry["texts"],
        "extra": entry["extra"],
        "printed_lines": list(_state["stdout"]),
    }


def sidecar(path, figure=None, extra=None):
    stem = os.path.splitext(path)[0]
    entry = _state["sidecars"].setdefault(stem, {"outputs": set(), "texts": [], "extra": {}})
    entry["outputs"].add(os.path.basename(path))
    if figure is not None:
        try:
            entry["texts"] = _texts(figure)
        except Exception:
            pass
    if extra:
        entry["extra"].update(extra)
    _write(stem, entry)


def _write(stem, entry):
    try:
        data = _build(entry)
        target = _target(stem)
        with _real_open(target, "w") as fh:
            json.dump(data, fh, indent=2, default=str)
            fh.write("\n")
    except Exception as exc:
        sys.stderr.write("figmeta: could not write sidecar for %s: %s\n" % (stem, exc))


def _flush_all():
    for stem, entry in list(_state["sidecars"].items()):
        _write(stem, entry)


def install():
    if _state["installed"]:
        return
    _state["installed"] = True
    _state["root"] = os.path.realpath(os.getcwd())
    builtins.open = _tracked_open
    if not isinstance(sys.stdout, _Tee):
        sys.stdout = _Tee(sys.stdout)
    atexit.register(_flush_all)
    try:
        import matplotlib.figure as mpl_figure
    except Exception:
        return
    original = mpl_figure.Figure.savefig

    def savefig(self, fname, *args, **kwargs):
        result = original(self, fname, *args, **kwargs)
        if isinstance(fname, (str, os.PathLike)):
            sidecar(os.fspath(fname), figure=self)
        return result

    mpl_figure.Figure.savefig = savefig
