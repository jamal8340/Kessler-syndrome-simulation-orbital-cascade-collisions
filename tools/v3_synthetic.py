"""Synthetic stand-in for the private full catalogue, only for integration tests."""
import json

import numpy as np

from kessler_sim import full_catalogue, orbits, study

EPOCH_JD = 2461405.39900547


def catalogue(path, n=400, seed=3):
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
    path.write_text(json.dumps(dict(schema_version=1, epoch_jd=EPOCH_JD, objects=objects)), encoding='utf-8')
    return path


def use(setattr_, path):
    """Point the loader and the provenance hash at the synthetic file."""
    setattr_(full_catalogue, 'DEFAULT_FULL_CATALOGUE', path)
    setattr_(study, 'DEFAULT_FULL_CATALOGUE', path)
