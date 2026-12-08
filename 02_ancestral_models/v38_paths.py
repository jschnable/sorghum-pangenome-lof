"""v3.8 (V38-15): explicit output paths. Every v3.8 script takes each output location from an environment variable that
must be set (no default), and refuses any location that could overwrite a frozen or earlier directory.

Allow release and work paths explicitly labelled v3.8 or higher (e.g. outputs_v3.8, work/step6_v3_8, or
work/v4/step6), as well as external scratch paths. Keep historical work and releases protected."""
import os
import re
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path

BASE = str(data_path('comparative_v6'))


def check(path, what='output'):
    p = os.path.realpath(os.path.abspath(path))
    b = os.path.realpath(BASE)
    if p == b or not p.startswith(b + os.sep):
        if p == b: raise SystemExit(f'v38_paths: {what} {path} is comparative_v6 itself')
        return p
    rel = os.path.relpath(p, b).split(os.sep)
    name = rel[1] if rel[0] == 'work' and len(rel) >= 2 else rel[0]
    version = re.search(r'(?:^|[_-])v(\d+)(?:[._-](\d+))?(?=$|[._-])', name)
    if (rel[0] == 'work' or rel[0].startswith('outputs_')) and version:
        if (int(version[1]), int(version[2] or 0)) >= (3, 8):
            return p
    raise SystemExit(f'v38_paths: {what} {path} needs a work or release version of v3.8 or later')


def out_dir(env, what=None, create=True):
    v = os.environ.get(env)
    if not v: raise SystemExit(f'v38_paths: {env} must be set explicitly (no default output path in v3.8)')
    p = check(v, what or env)
    if create: os.makedirs(p, exist_ok=True)
    return p


def in_dir(env, what=None):
    """an explicitly given input directory (may be a frozen one; it is only read)"""
    v = os.environ.get(env)
    if not v: raise SystemExit(f'v38_paths: {env} must be set explicitly')
    if not os.path.isdir(v): raise SystemExit(f'v38_paths: {env}={v} is not a directory')
    return os.path.realpath(v)
