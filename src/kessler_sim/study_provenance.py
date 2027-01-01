"""Narrow compatibility rule for the synthetic-parent classification correction.

Old non-impact trajectories did not execute initial_impact. The only other
model-source change was canonicalizing text line endings in provenance().
Keep old metadata intact; do not extend this rule to any other revision.
"""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess

OLD = {
    'study.py': 'a368231dc2ac9d178f46d19096f7c636928eec251d21a564496491677dedfbb2',
    'cascade_preview.py': '49ac6612ffcd5e1362ec7148abe6b2ac1f99deb5d743f794bb615d7d591b3bc6',
}
CORRECTED = {
    'study.py': '98d52528b707945ddd0675a3e24bc16acf1932bf5a8f3a60107e229aa3d45b35',
    'cascade_preview.py': 'd0aadeee2d3cab495b5a4f5df0f8800409f4a6b4853788db442a1824a6ae958e',
}


def compatible(actual, current, *, impact):
    if actual == current:
        return True
    if impact or any(current.get(k) != v for k, v in CORRECTED.items()):
        return False
    return actual == dict(current, **OLD)


# ---------------------------------------------------------------------------
# V4 manifest. Separate from the V1-V3 rules above: no compatibility exceptions.
# ---------------------------------------------------------------------------
SCHEMA_V4 = 1
_PACKAGE = Path(__file__).resolve().parent
_ROOT = _PACKAGE.parents[1]
_MODEL = ('study', 'study_v4', 'study_provenance', 'measurements', 'scenario', 'catalogue',
          'missions', 'cascade', 'engine', 'state', 'orbits', 'orbit_history', 'drag', 'fast_drag',
          'breakup', 'full_catalogue', 'failures', 'residual_remnants', 'cascade_preview')
_ANALYSIS = ('tools/validate_v4.py', 'tools/audit_study.py', 'tools/audit_cube_geometry.py',
             'src/kessler_sim/study_report.py',
             'src/data_pipeline/object_parameters.py', 'src/data_pipeline/process_TLE_to_json.py')


def sha_file(path, *, text=False):
    """SHA-256 of a file. Sources ignore the CRLF that Git for Windows may add;
    inputs and libraries are hashed byte for byte."""
    data = Path(path).read_bytes()
    return hashlib.sha256(data.replace(b'\r\n', b'\n') if text else data).hexdigest()


def digest(obj):
    """Identifier of a JSON-compatible object."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':'),
                                     allow_nan=False).encode()).hexdigest()


def model_sources():
    files = [_PACKAGE / f'{name}.py' for name in _MODEL]
    files += [_PACKAGE / 'fast_drag.cpp', _PACKAGE.parent / 'collision_physics/fragmentation.py']
    return {f.relative_to(_ROOT).as_posix(): sha_file(f, text=True) for f in files}


def _compiler():
    command = os.environ.get('CXX', 'c++')
    try:
        out = subprocess.run([command, '--version'], capture_output=True, text=True, timeout=30)
        return out.stdout.splitlines()[0] if out.returncode == 0 and out.stdout else None
    except (OSError, subprocess.TimeoutExpired):
        return None


def environment(backend):
    import numpy
    import scipy
    import sgp4
    return dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                sgp4=sgp4.__version__, platform=platform.platform(), backend=backend,
                generator=type(numpy.random.default_rng(0).bit_generator).__name__,
                compiler=_compiler() if backend == 'cpp' else None,
                compile_command=('python -m kessler_sim.fast_drag: -std=c++17 -O3 -ffp-contract=off '
                                 '-fPIC -shared (a manual build is identified by the library hash)')
                if backend == 'cpp' else None)


def v4_manifest(*, inputs, registry, run_config, backend, library=None, synthetic=False):
    """Identity of a V4 campaign.

    inputs: {role: path} of binary inputs; registry: the generated case table;
    run_config: the actual launch settings; library: the loaded native library.
    A change of `model_and_data` or `run_config` invalidates stored runs; a change of
    `analysis` only requires a new report.
    """
    if (backend == 'cpp') != (library is not None):
        raise ValueError('the C++ backend, and only it, needs the library file')
    files = model_sources()
    files.update({f'input:{role}': sha_file(path) for role, path in inputs.items()})
    if library is not None:
        files['library:_fast_drag'] = sha_file(library)
    analysis = {name: sha_file(_ROOT / name, text=True) for name in _ANALYSIS if (_ROOT / name).is_file()}
    return dict(schema=SCHEMA_V4, synthetic=bool(synthetic),
                model_and_data=dict(id=digest(files), files=files),
                plan=dict(id=digest(registry), registry=registry),
                run_config=dict(id=digest(run_config), **run_config),
                analysis=dict(id=digest(analysis), files=analysis),
                environment=environment(backend))
