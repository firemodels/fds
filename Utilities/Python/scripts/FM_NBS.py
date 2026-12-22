"""
FM_NBS.py

Compute the time for the smoke front to travel between Stations 6 and 2 of the corridor in the FM/NBS Multi-Room Experiments.
The front arrives when the extinction coefficient 5 cm below the ceiling exceeds 0.1 1/m. The devices 'Sta 6 Front' and
'Sta 2 Front' have this SETPOINT, and FDS logs the time step at which each one activates in CHID_devc_ctrl_log.csv, so the
transit time does not depend on DT_DEVC. With this criterion, the original photometer records of Tests 19 and 21 give 19 s
and 20 s; the test report gives 21 s for both.
"""

import os
import pandas as pd

outdir = '../../../out/FM_NBS/'

def arrival_time(L, device):
    hit = L[(L['ID'] == device) & (L['State'] == 'T')]
    return hit['Time (s)'].iloc[0] if len(hit) else float('nan')

rows = []
for test in [4, 5, 17, 18, 19, 20, 21, 22]:
    filename = os.path.join(outdir, f'FM_NBS_Test_{test:02d}_devc_ctrl_log.csv')
    L = pd.read_csv(filename, dtype=str, skipinitialspace=True)
    L.columns = L.columns.str.strip()
    L = L.apply(lambda c: c.str.strip())
    L['Time (s)'] = L['Time (s)'].astype(float)
    t6, t2 = arrival_time(L, 'Sta 6 Front'), arrival_time(L, 'Sta 2 Front')
    rows.append([test, t6, t2, t2 - t6])

df = pd.DataFrame(rows, columns=['Test', 'Arrival Sta 6', 'Arrival Sta 2', 'Transit Time'])
df.to_csv(os.path.join(outdir, 'FM_NBS_Smoke_Transit_Time.csv'), index=False, float_format='%.1f')
