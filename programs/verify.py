"""Run all fifteen replication modules as separate processes."""
import subprocess, sys
from pathlib import Path
if not __debug__:raise SystemExit('Run without optimization flags')
for script in ('large_news.py','stabilization.py','support.py','thresholds.py','cuts.py','direct.py','employment.py','nonlinear.py','policy_bounds.py','reproduce_joint.py','frontier.py','sensitivity.py','crosscheck.py','continuum.py','independent_sides.py'):
    print('---',script,'---',flush=True)
    subprocess.run([sys.executable,'-B',script],cwd=Path(__file__).resolve().parent,check=True)
print('ALL FIFTEEN MODULES PASSED')
