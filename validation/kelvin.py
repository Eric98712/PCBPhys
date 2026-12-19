"""Recheck Analog Dialogue 46-06 Table 1. Only a nominal-model baseline."""
from pathlib import Path
import csv
from math import isclose

ROOT=Path(__file__).resolve().parent


def run():
    with (ROOT/'measurements'/'kelvin.csv').open(encoding='utf8') as f:
        observations=list(csv.DictReader(f))
    current_A = 20.
    nominal_mohm = .5
    baseline_mv = current_A*nominal_mohm
    for row in observations:
        v=float(row['observed_mV'])
        r=v/current_A*1000.
        de=(v-baseline_mv)/baseline_mv*100.
        if not isclose(abs(de),float(row['reported_abs_error_pct']),abs_tol=1e-8):
            raise ValueError("Mismatch with Table 1")
        row.update(nominal_mV=baseline_mv, effective_uohm=round(r,6),
                   signed_delta_uohm=round(r-1000*nominal_mohm,6),
                   signed_error_pct=round(de,6))
    results=ROOT/'results'
    results.mkdir(exist_ok=True)
    with (results/'kelvin.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(observations[0]))
        w.writeheader()
        w.writerows(observations)
    return observations


if __name__=='__main__':
    for r in run():
        print(r['footprint'],r['sense'],r['effective_uohm'],'uOhm',r['signed_error_pct'],'%')
