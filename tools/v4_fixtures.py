"""SYNTHETIC inputs shared by the V4 package P2 tests and nothing else."""
import json

import v3_synthetic as synthetic


def dense_catalogue(path, n=600, radius_m=200.):
    """Crowded shell with oversized bodies, so that short runs do produce collisions."""
    synthetic.catalogue(path, n=n, classes=True)
    data = json.loads(path.read_text(encoding='utf-8'))
    for k, o in enumerate(data['objects']):
        o['mean_elements'][0] = 6371. + 800. + (k % 40) * .5
        o['radius_m'] = radius_m
        if o['category'] == 'active':
            o['name'] = f"{('STARLINK', 'ONEWEB', 'SYNTHETIC')[(k // 3) % 3]} {k}"
    path.write_text(json.dumps(data), encoding='utf-8')
    return path
