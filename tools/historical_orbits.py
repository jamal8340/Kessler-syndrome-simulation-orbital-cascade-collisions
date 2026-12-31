"""Historical scenarios with published pre-event parent orbits (experimental, V3).

No source used here gives a state vector: only perigee, apogee and inclination.
The node, the argument of perigee and the anomaly at the event are NOT known.
Construction, identical for every scenario:

* a, e, i from PARENTS; masses and radii as in the idealised scenarios;
* each parent is placed at the latitude and longitude of the idealised meeting
  point, on the same (ascending or descending) branch; the node follows from that;
* the true anomaly there is a free parameter ``phase`` (default 90 deg);
* radii of the two parents may differ by some km. The orbits are not adjusted:
  the breakup code starts all fragments at the heavier object's position.

With historical TLEs (for example from Space-Track) the geometry can be computed
instead of assumed: ``python tools/historical_orbits.py check file.tle``.
"""
import argparse
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path

import numpy as np
from sgp4.api import Satrec, jday

from kessler_sim import load_scenario, orbits
from kessler_sim.scenario import SCENARIO_DIR, resolve

ODQN_11 = 'NASA ODQN 11(2), April 2007: 845 x 865 km, 98.6 deg before the test'
ODQN_26 = 'NASA ODQN 26(1), March 2022: 490 x 465 km, 82.6 deg before the test'
PARENTS = {
    # NORAD id: perigee km, apogee km, inclination deg, source
    24946: (774., 780., 86.39, 'GCAT satcat, orbit of 1997-10-14 (12 years before the event)'),
    22675: (781., 806., 74.04, 'GCAT satcat, orbit of 1993-07-23 (16 years before the event)'),
    25730: (845., 865., 98.6, ODQN_11),
    13552: (465., 490., 82.6, ODQN_26),
}
SCENARIOS = {
    'iridium_cosmos_2009': 'iridium_cosmos_2009_gcat',
    'fengyun_1c_2007': 'fengyun_1c_2007_odqn',
}
EVENTS = {
    'iridium_cosmos_2009': datetime(2009, 2, 10, 16, 56, tzinfo=timezone.utc),
    'fengyun_1c_2007': datetime(2007, 1, 11, 22, 26, tzinfo=timezone.utc),
    'cosmos_1408_2021': datetime(2021, 11, 15, 2, 50, tzinfo=timezone.utc),
}


def elements(oid, lat, lon, northbound, phase_deg):
    """Scenario elements that are at (lat, lon) at the event with true anomaly ``phase``."""
    hp, ha, inc_deg, _ = PARENTS[oid]
    a, e = orbits.R_EQ + (hp + ha) / 2, (ha - hp) / (2 * orbits.R_EQ + ha + hp)
    inc = np.radians(inc_deg)
    s = np.clip(np.sin(lat) / np.sin(inc), -1., 1.)
    u = np.arcsin(s)
    if not northbound:
        u = np.pi - u
    raan = lon - np.arctan2(np.cos(inc) * np.sin(u), np.cos(u))
    nu = np.radians(phase_deg)
    big_e = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    return dict(a_km=float(a), e=float(e), i_deg=inc_deg,
                raan_deg=float(np.degrees(raan) % 360), argp_deg=float(np.degrees(u - nu) % 360),
                mean_anomaly_deg=float(np.degrees(big_e - e * np.sin(big_e)) % 360))


def state(el, t_ref):
    """r, v of scenario elements at their reference time."""
    values = orbits.Elements(*(np.array([x], float) for x in (
        el['a_km'], el['e'], np.radians(el['i_deg']), np.radians(el['raan_deg']),
        np.radians(el['argp_deg']), np.radians(el['mean_anomaly_deg']))))
    r, v = orbits.elements_to_state(values, np.zeros(1))
    return r[0], v[0]


def specification(name, phase=90., latitude_argument=60.):
    """Experimental scenario for one event. ``latitude_argument`` is used for 1408 only."""
    if name == 'cosmos_1408_2021':
        return cosmos_1408(phase, latitude_argument)
    spec = json.loads(resolve(name).read_text(encoding='utf-8'))
    sim = load_scenario(name)
    t = spec['breakups'][0]['t_s']
    target = spec['objects'][0]['id']
    r, v = sim.table.states(t, [sim.table.row(target)])
    lat = np.arcsin(r[0, 2] / np.linalg.norm(r[0]))
    lon = np.arctan2(r[0, 1], r[0, 0])
    for obj in spec['objects']:
        if obj['id'] in PARENTS:
            _, vel = sim.table.states(t, [sim.table.row(obj['id'])])
            obj['elements'] = elements(obj['id'], lat, lon, vel[0, 2] > 0, phase)
            obj['t_ref_s'] = t
        else:
            # ASAT interceptor: not a catalogued orbit. Keep its velocity and put it
            # where the target now is.
            moved, _ = state(spec['objects'][0]['elements'], t)
            obj['state']['r_km'] = [round(float(x), 6) for x in moved]
    spec.update(name=SCENARIOS[name], description=describe(name, phase))
    return with_v3(spec)


def cosmos_1408(phase, latitude_argument):
    t = 600
    u = np.radians(latitude_argument)
    inc = np.radians(PARENTS[13552][2])
    lat = np.arcsin(np.sin(inc) * np.sin(u))
    target = elements(13552, lat, 0., np.cos(u) >= 0, phase)
    r, v = state(target, t)
    up = r / np.linalg.norm(r)
    east = np.cross([0., 0., 1.], up)
    east /= np.linalg.norm(east)
    # Direct-ascent interceptor: rises steeply, only Earth rotation sideways.
    velocity = 1.5 * up + .4 * east
    spec = dict(
        catalogue=False, epoch_utc='2021-11-15T02:40:00Z', seed=2021, l_min_m=.1,
        max_fragments=5000, reentry_altitude_km=150,
        objects=[
            dict(id=13552, name='COSMOS 1408', category='satellite', mass_kg=1750.,
                 radius_m=1.6, t_ref_s=t, elements=target),
            dict(id=900002, name='ASAT INTERCEPTOR 2021', category='rocket_body', mass_kg=20.,
                 radius_m=.3, t_ref_s=t, t_created_s=324,
                 state=dict(r_km=[float(x) for x in r], v_kms=[float(x) for x in velocity])),
        ],
        breakups=[dict(t_s=t, id_a=13552, id_b=900002)])
    spec.update(name='cosmos_1408_2021_odqn', description=describe('cosmos_1408_2021', phase))
    return with_v3(spec)


def with_v3(spec):
    spec.update(am_model='parental_v2', max_proxy_fraction=.5, track_residual_remnants=True,
                velocity_cap='per_fragment')
    for obj in spec['objects']:
        obj['am_parent_type'] = 'RB' if obj['id'] >= 900000 else 'SC'
    return spec


def describe(name, phase):
    text = ('EXPERIMENTAL V3, built by tools/historical_orbits.py. Perigee, apogee and '
            'inclination are published values, not state vectors at the event. Node and '
            f'anomaly are constructed (true anomaly {phase:g} deg at the event). ')
    ids = {'iridium_cosmos_2009': (24946, 22675), 'fengyun_1c_2007': (25730,),
           'cosmos_1408_2021': (13552,)}[name]
    text += ' '.join(f'{oid}: {PARENTS[oid][3]}.' for oid in ids)
    if name != 'iridium_cosmos_2009':
        text += (' ASAT test: the interceptor is not a catalogued satellite; its trajectory '
                 'and mass are assumptions.')
    if name == 'cosmos_1408_2021':
        text += (' Mass 1750 kg (ODQN, GCAT); radius from the GCAT length 3.2 m; the breakup '
                 'latitude and the time of day (GCAT: 0250?) are uncertain.')
    return text


def geometry(spec):
    """Relative state of the two objects at the breakup, without running it."""
    probe = dict(spec, breakups=[])
    path = Path(spec['_path'])
    path.write_text(json.dumps(probe), encoding='utf-8')
    sim = load_scenario(path)
    pair = spec['breakups'][0]
    rows = [sim.table.row(pair['id_a']), sim.table.row(pair['id_b'])]
    r, v = sim.table.states(pair['t_s'], rows)
    cos = v[0] @ v[1] / np.linalg.norm(v[0]) / np.linalg.norm(v[1])
    return dict(altitude_km=float(np.linalg.norm(r[0]) - orbits.R_EQ),
                latitude_deg=float(np.degrees(np.arcsin(r[0, 2] / np.linalg.norm(r[0])))),
                separation_km=float(np.linalg.norm(r[0] - r[1])),
                v_rel_kms=float(np.linalg.norm(v[0] - v[1])),
                crossing_angle_deg=float(np.degrees(np.arccos(np.clip(cos, -1, 1)))))


def read_tle(path):
    lines = [x.rstrip() for x in Path(path).read_text(encoding='utf-8').splitlines() if x.strip()]
    sets = {}
    for first, second in zip(lines, lines[1:]):
        if first.startswith('1 ') and second.startswith('2 '):
            sat = Satrec.twoline2rv(first, second)
            sets.setdefault(sat.satnum, []).append(sat)
    return sets


def tle_states(path, when):
    """SGP4 (TEME) state of the last element set not later than ``when``, per object."""
    jd, fr = jday(when.year, when.month, when.day, when.hour, when.minute,
                  when.second + when.microsecond / 1e6)
    out = {}
    for oid, sats in read_tle(path).items():
        before = [s for s in sats if s.jdsatepoch + s.jdsatepochF <= jd + fr]
        if not before:
            continue
        sat = max(before, key=lambda s: s.jdsatepoch + s.jdsatepochF)
        error, r, v = sat.sgp4(jd, fr)
        if error:
            raise ValueError(f'SGP4 error {error} for object {oid}')
        out[oid] = dict(r=np.array(r), v=np.array(v),
                        age_days=jd + fr - sat.jdsatepoch - sat.jdsatepochF)
    return out


def check_tle(path, when, window_s=30.):
    """Geometry from TLEs; for two objects also the closest approach near ``when``."""
    states = tle_states(path, when)
    if not states:
        raise ValueError('no element set earlier than the event')
    for oid, s in states.items():
        radius = np.linalg.norm(s['r'])
        print(f"{oid}: age {s['age_days']:.2f} d, altitude {radius - orbits.R_EQ:.1f} km, "
              f"speed {np.linalg.norm(s['v']):.3f} km/s, "
              f"TEME latitude {np.degrees(np.arcsin(s['r'][2] / radius)):.1f} deg")
    if len(states) == 2:
        offsets = np.arange(-window_s, window_s + .01, .05)
        samples = [tle_states(path, when + timedelta(seconds=float(x))) for x in offsets]
        a, b = states
        miss = [np.linalg.norm(s[a]['r'] - s[b]['r']) for s in samples]
        k = int(np.argmin(miss))
        print(f'closest approach {miss[k]:.3f} km at {offsets[k]:+.2f} s, relative speed '
              f"{np.linalg.norm(samples[k][a]['v'] - samples[k][b]['v']):.3f} km/s"
              + ('  (at the window edge: widen --window)' if k in (0, len(offsets) - 1) else ''))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('write', help='write the experimental scenario files')
    check = sub.add_parser('check', help='geometry from historical TLEs')
    check.add_argument('tle', type=Path)
    check.add_argument('--event', choices=EVENTS, default='iridium_cosmos_2009')
    check.add_argument('--window', type=float, default=30.)
    args = parser.parse_args()
    if args.command == 'check':
        check_tle(args.tle, EVENTS[args.event], args.window)
        return
    for name in EVENTS:
        spec = specification(name)
        path = SCENARIO_DIR / f"{spec['name']}.json"
        path.write_text(json.dumps(spec, indent=4) + '\n', encoding='utf-8')
        print(path.name)


if __name__ == '__main__':
    main()
