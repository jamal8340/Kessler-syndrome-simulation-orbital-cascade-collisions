from datetime import datetime, timezone
from pathlib import Path
import sys
import json
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from validate_historical_survival import run_case,TLE_DIR

@pytest.mark.parametrize('name,n_modes',[('iridium_cosmos_2009',2),('fengyun_1c_2007',3)])
def test_survival_accounting(name,n_modes):
    report=run_case(name,1,0,TLE_DIR,datetime(2026,11,12,tzinfo=timezone.utc))
    assert len(report['modes'])==n_modes
    for mode in report['modes'].values():
        assert mode['invariant_violations']==0
        for row in mode['per_seed']:
            for p in row['parents'].values():
                assert p['count']+p['drag_lost']==p['initial_count']
                assert p['drag_lost']>=0
                assert p['count_ratio']>=0
    json.dumps(report,allow_nan=False)
