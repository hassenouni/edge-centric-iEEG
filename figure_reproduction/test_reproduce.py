from pathlib import Path
import sys,json,math
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('figures')
a=json.loads((p/'audit.json').read_text())
assert math.isclose(a['figure2']['table2']['hcs']['mean'],10.433333333333334)
assert math.isclose(a['figure4']['mean'],22.875)
assert math.isclose(a['figure5']['soz_difference']['mean'],33)
assert math.isclose(a['figure5']['fraction_increase']+a['figure5']['fraction_decrease'],1)
for f in ['2A','2B','3','4','5','6','6_sensitivity']:
    assert (p/f'Figure_{f}.png').stat().st_size>1000
print('All figure generation smoke checks passed. This is not validation of the raw iEEG experiments.')
