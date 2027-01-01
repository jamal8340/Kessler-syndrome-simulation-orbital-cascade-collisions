"""Synthetic stand-in for the private full catalogue, only for integration tests."""
import json

import numpy as np

from kessler_sim import full_catalogue, orbits, study

EPOCH_JD = 2461405.39900547


def catalogue(path, n=400, seed=3, *, classes=False):
    rng = np.random.default_rng(seed)
    objects = []
    for k in range(n):
        category = ('active', 'debris', 'rocket_body')[k % 3]
        altitude = rng.uniform(350., 1200.)
        objects.append(dict(
            norad_id=1000 + k, name=f'SYNTHETIC {k}', category=category,
            maneuverable=category == 'active', mass_kg=300. if category != 'debris' else 1.,
            radius_m=1. if category != 'debris' else .1, am_m2_per_kg=float(rng.uniform(.005, .1)),
            param_source='decay_fit' if category == 'debris' else 'synthetic',
            mean_elements=[orbits.R_MEAN + altitude, float(rng.uniform(0., .01)),
                           float(np.radians(rng.choice([53., 98., 74.]))),
                           *(rng.uniform(0., 2 * np.pi, 3).tolist()), 0.]))
    if classes:      # explicit catalogue classes, as the importer writes them
        for k, o in enumerate(objects):
            o['object_class'] = ('active_payload', 'debris', 'rocket_body')[k % 3]
    path.write_text(json.dumps(dict(schema_version=1, epoch_jd=EPOCH_JD, objects=objects)), encoding='utf-8')
    return path


def use(setattr_, path):
    """Point the loader and the provenance hash at the synthetic file."""
    setattr_(full_catalogue, 'DEFAULT_FULL_CATALOGUE', path)
    setattr_(study, 'DEFAULT_FULL_CATALOGUE', path)


def _write(path, text):
    """Leave an identical file alone: pool workers share one directory and read while others start."""
    if not path.is_file() or path.read_text(encoding='utf-8') != text:
        path.write_text(text, encoding='utf-8')


def atmosphere(directory, setattr_=setattr):
    """SYNTHETIC forecast and F10.7 x Ap density tables, independent of the data files."""
    from pathlib import Path

    from kessler_sim import drag
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    forecast = directory / 'synthetic_solar_forecast.csv'
    years = 2026.5 + np.arange(184) / 12.
    cycle = 130. - 50. * np.cos(2. * np.pi * (years - 2030.5) / 11.)
    lines = ['# SYNTHETIC test data, not NASA MSFC',
             'decimal_year,f107_p5,f107_p50,f107_p95,ap_p5,ap_p50,ap_p95']
    lines += [f'{y:.4f},{f - 10:.1f},{f:.1f},{f + 30:.1f},7,10,18' for y, f in zip(years, cycle)]
    _write(forecast, '\n'.join(lines) + '\n')
    density = directory / 'synthetic_density_f107_ap.csv'
    rows = ['SYNTHETIC f107,ap,' + ','.join(f'h{h:.0f}' for h in drag._HEIGHT)]
    for k, f107 in enumerate(drag._F107):
        for ap in (5., 15., 50.):
            values = np.exp(drag._MSIS_LOG_DENSITY[k]) * (1. + .004 * (ap - 10.))
            rows.append(','.join([repr(float(f107)), repr(ap), *(repr(float(v)) for v in values)]))
    _write(density, '\n'.join(rows) + '\n')
    setattr_(drag, 'SOLAR_ACTIVITY_FILE', forecast)
    setattr_(drag, 'AP_DENSITY_FILE', density)
    setattr_(study, 'SOLAR_ACTIVITY_FILE', forecast)
    setattr_(study, 'AP_DENSITY_FILE', density)
    for table in (drag.solar_cycle_table, drag.forecast_ap_table, drag.ap_density_table):
        table.cache_clear()
    from kessler_sim import fast_drag
    fast_drag.parameters.cache_clear()


def worker_setup(catalogue_path, atmosphere_directory):
    """Process pool initializer: the substitutions do not survive into new processes."""
    use(setattr, catalogue_path)
    atmosphere(atmosphere_directory)
