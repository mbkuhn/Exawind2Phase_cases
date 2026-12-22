"""Compute LC2.1 metrics for every OC6 Phase Ia participant submission and write a small CSV.

The raw OC6 Phase Ia LC2 files (oc6.phase1a.<participant>.lc21.hyd) are ~1 MB each; only the
experiment (exp0) and NREL OpenFAST (nrel) files are kept in reference_data/. This script
condenses the rest into reference_data/oc6_lc21_participant_metrics.csv.

Usage:
    python make_participant_metrics.py /path/to/OC6_PhaseIa_dataset_and_more/LC2_loads_forced_osc [lc21|lc23]
lc23 writes ../../LC2.3/post_processing/reference_data/oc6_lc23_participant_metrics.csv.
Data source: OC6 Phase Ia dataset, https://data.openei.org/submissions/4474
"""
import glob
import os
import sys

import lc21_analysis as la

src = sys.argv[1]
case = sys.argv[2] if len(sys.argv) > 2 else 'lc21'
# full-scale oscillation periods (s); LC2.3 is the model-scale 4.410932 s times sqrt(50)
PERIOD = {'lc21': la.PERIOD_FS, 'lc23': 4.410932 * la.LF**0.5}[case]
omega = 2 * 3.141592653589793 / PERIOD
here = os.path.dirname(os.path.abspath(__file__))
outdir = os.path.join(here, 'reference_data') if case == 'lc21' else \
    os.path.join(here, '..', '..', 'LC2.3', 'post_processing', 'reference_data')
out = os.path.join(outdir, f'oc6_{case}_participant_metrics.csv')
rows = []
for f in sorted(glob.glob(os.path.join(src, f'oc6.phase1a.*.{case}.hyd'))):
    name = os.path.basename(f).split('.')[2]
    s = la.load_oc6(f, name)
    r = la.analyze(s, omega)
    rows.append((name, r['A'], r['Ca'], r['B'], r['Bq'], r['Fx']['amp'][0], r['Fx']['phase_deg'],
                 r['Fx']['amp'][2], r['My']['amp'][0], r['My']['phase_deg'],
                 la.psd_sum(s.t, s.Fx, 1.0 / PERIOD), la.psd_sum(s.t, s.My, 1.0 / PERIOD)))
with open(out, 'w') as f:
    f.write('participant,A,Ca,B,Bq,Fx1,Fx1_phase_deg,Fx3,My1,My1_phase_deg,psd_sum_Fx,psd_sum_My\n')
    for r in rows:
        f.write(r[0] + ',' + ','.join(f'{v:.6e}' for v in r[1:]) + '\n')
print(f'wrote {len(rows)} participants to {out}')
