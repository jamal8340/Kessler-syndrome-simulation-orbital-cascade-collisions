"""Narrow compatibility rule for the synthetic-parent classification correction.

Old non-impact trajectories did not execute initial_impact. The only other
model-source change was canonicalizing text line endings in provenance().
Keep old metadata intact; do not extend this rule to any other revision.
"""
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
