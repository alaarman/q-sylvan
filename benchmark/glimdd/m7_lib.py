#!/usr/bin/env python3
"""Shared helpers of the M7 experiment scripts (stdlib only; run every script with python3 -I).

Records: one JSON object per line (schema "m7/1"), written by glimdd_m7 and completed by m7_run.py
(job id, exit status, RSS), or made by m7_run.py from the QASM runner's JSON or for a run that did
not finish. Instance files: text, one record per line, whitespace-separated tokens, the first the
record's key, '#' a comment (m7_core.h). Verdicts: what the predict_*.py modules return to
m7_collect.py.

python3 -I leaves the script's directory off sys.path, so the scripts here add it themselves
(add_own_dir) before importing each other.
"""
import json
import math
import os
import sys

SCHEMA = "m7/1"

# Statuses of a record. Only "finished" is compared with a prediction; the others are "not
# finished", never a miss (design_m7.md 1.4).
FINISHED = "finished"
NOT_FINISHED = ("timeout", "table-full", "error", "crash", "check-failed")

# The owner of each family (design_m7.md 2); m7_collect.py imports predict_<owner without "fam-">.py.
FAMILY_OWNER = {
    "hyper": "fam-diag", "grid": "fam-diag", "biased": "fam-diag", "iqp": "fam-diag",
    "css": "fam-struct", "ds": "fam-struct", "qft": "fam-struct", "sum": "fam-struct",
    "chain": "fam-chain",
}

# Verdict statuses and kinds.
MET, MISSED, NA, NOT_FIN = "met", "missed", "n.a.", "not-finished"
KINDS = ("exact", "bound", "relational", "oracle", "check", "growth", "na")


def add_own_dir():
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)


# --- JSONL -------------------------------------------------------------------------------------

def read_jsonl(paths):
    """All records of the files, in order; a malformed line stops with its file and line number."""
    out = []
    for path in paths:
        with open(path) as f:
            for no, line in enumerate(f, 1):
                line = line.strip()
                if not line:
                    continue
                try:
                    out.append(json.loads(line))
                except ValueError as e:
                    raise SystemExit("%s:%d: not JSON (%s)" % (path, no, e))
    return out


def append_jsonl(path, rec):
    with open(path, "a") as f:
        f.write(json.dumps(rec, sort_keys=True) + "\n")
        f.flush()
        os.fsync(f.fileno())


# --- Instance files ---------------------------------------------------------------------------

def write_instance(path, records, comments=()):
    """records: (key, value, ...) tuples; values are written with str()."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        for c in comments:
            f.write("# %s\n" % c)
        for r in records:
            f.write(" ".join(str(t) for t in r) + "\n")


def read_instance(path):
    """[(key, [token, ...]), ...] in file order."""
    out = []
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].split()
            if line:
                out.append((line[0], line[1:]))
    return out


def inst_first(inst, key, default=None):
    for k, toks in inst:
        if k == key:
            return toks
    return default


# --- Records -----------------------------------------------------------------------------------

def group_str(rec):
    g = rec.get("group")
    if not g:
        return "none"
    return "%d,%d%s" % (g["k"], g["q"], ",x" if g["x"] else "")


def run_key(rec, build=None):
    """A short name of a run (and build) for the tables."""
    inst = rec.get("instance") or "-"
    s = "%s [%s] %s/%s" % (os.path.basename(inst), group_str(rec), rec.get("weights"), rec.get("merging"))
    if rec.get("tag"):
        s += " tag=%s" % rec["tag"]
    if build:
        s += " %s" % build
    return s


def done_builds(rec):
    """(name, build) of the builds that reached their end."""
    return [(k, b) for k, b in sorted((rec.get("builds") or {}).items()) if b.get("done")]


# --- Verdicts ----------------------------------------------------------------------------------

def verdict(family, row, source, kind, status, key, detail=""):
    assert kind in KINDS and status in (MET, MISSED, NA, NOT_FIN), (kind, status)
    return {"family": family, "row": row, "source": source, "kind": kind, "status": status, "key": key, "detail": detail}


def not_finished(family, row, source, rec):
    return verdict(family, row, source, "na", NOT_FIN, run_key(rec), "status %s" % rec.get("status"))


def levels_str(v):
    return "".join(str(x) if x < 10 else "+" for x in v) if len(v) <= 64 else "%d levels" % len(v)


def levels_equal(pred, got):
    """(ok, detail) for per-level counts that must be equal."""
    if list(pred) == list(got):
        return True, "levels %s" % levels_str(got)
    return False, "want %s got %s" % (levels_str(pred), levels_str(got))


def levels_at_most(bound, got):
    """(ok, detail) for per-level counts bounded above; the detail says whether every level is equal."""
    if len(bound) != len(got):
        return False, "length %d vs %d" % (len(bound), len(got))
    if all(g <= b for g, b in zip(got, bound)):
        return True, "%s (bound %s, %s)" % (levels_str(got), levels_str(bound), "equal" if list(got) == list(bound) else "below")
    return False, "got %s above bound %s" % (levels_str(got), levels_str(bound))


# --- Fits for growth rows ------------------------------------------------------------------------

FIT_MIN_X = 3   # a fit needs this many distinct x values: through 2 the line is exact and r2 = 1 says nothing


def fit_exponential(xs, ys):
    """Least squares of log2 y = a + b x over the points with y > 0: {a, b, base, r2, points}; None ("no
    fit") if they have fewer than FIT_MIN_X distinct x values."""
    pts = [(float(x), math.log2(y)) for x, y in zip(xs, ys) if y > 0]
    if len({p[0] for p in pts}) < FIT_MIN_X:
        return None
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - mx) ** 2 for p in pts)
    if sxx == 0:
        return None
    sxy = sum((p[0] - mx) * (p[1] - my) for p in pts)
    b = sxy / sxx
    a = my - b * mx
    ss = sum((p[1] - my) ** 2 for p in pts)
    res = sum((p[1] - a - b * p[0]) ** 2 for p in pts)
    r2 = 1.0 - res / ss if ss > 0 else 1.0
    return {"a": a, "b": b, "base": 2.0 ** b, "r2": r2, "points": n}


def fit_power(xs, ys):
    """Least squares of log2 y = a + b log2 x: {a, b, r2, points}; None as fit_exponential."""
    pts = [(x, y) for x, y in zip(xs, ys) if x > 0 and y > 0]
    if len({p[0] for p in pts}) < FIT_MIN_X:
        return None
    f = fit_exponential([math.log2(x) for x, _ in pts], [y for _, y in pts])
    if f is not None:
        f = {"a": f["a"], "b": f["b"], "r2": f["r2"], "points": f["points"]}
    return f
