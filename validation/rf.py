"""Measure a stepped microstrip using public VNA records from Ziad Hatab.

Calibration uses five reference lines, one short, and two switch terms. The DUT
is held out of the calibration. The field-free prediction has no fitting step.
All magnitudes are relative to the TRL reference line, not an absolute 50-ohm
renormalization. See README.md and measurements/mtrl/provenance.json.
"""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from skrf.network import Network
from skrf.calibration import TUGMultilineTRL, NISTMultilineTRL

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "measurements" / "mtrl"
C0 = 299792458.
LENGTH_M = 20.e-3   # DUT Gerber 19.998 mm, rounded
WIDTH_MM = .88
REF_WIDTH_MM = 2.94
HEIGHT_MM = 1.6     # total nominal board thickness as an approximation
ER = 4.3            # generic homogeneous laminate assumption
TRL_ER_EST = 3.5    # calibration phase branch guess as in upstream main.py
MAX_GHZ = 14.       # kit author's stated upper end of the stable band


def load():
    manifest = json.loads((DATA/'provenance.json').read_text(encoding='utf8'))
    for filename, expected_hash in manifest['files_sha256'].items():
        if hashlib.sha256((DATA/filename).read_bytes()).hexdigest() != expected_hash:
            raise ValueError(f"Reference file changed: {filename}")
    def read(name):
        return Network(str(DATA/name))[f'0.1ghz-{MAX_GHZ}ghz']
    lengths = [0., .0025, .01, .015, .05]
    lines = [read(f'line_{s}mm.s2p') for s in ['0_0','2_5','10_0','15_0','50_0']]
    sw = (read('Gamma_21.s1p'), read('Gamma_12.s1p'))
    short = read('short_0_0mm.s2p')
    step = read('step_line.s2p')
    for n in [*lines, *sw, short]:
        if not np.array_equal(n.f, step.f):
            raise ValueError("Mismatched sweep")
    return lines, lengths, sw, short, step


def calibrate():
    lines, lengths, sw, short, dut = load()
    tug = TUGMultilineTRL(line_meas=lines, line_lengths=lengths,
                          er_est=TRL_ER_EST, reflect_meas=short, reflect_est=-1,
                          switch_terms=sw)
    nist = NISTMultilineTRL(measured=[lines[0],short,*lines[1:]],Grefls=[-1],
                            l=lengths, er_est=TRL_ER_EST, switch_terms=sw)
    return tug.apply_cal(dut), nist.apply_cal(dut)


def held_out_line():
    """Leave out 50 mm, then predict its transmission using shorter standards.

    Tests propagation/calibration consistency on one kit, not board generality.
    """
    lines, lengths, sw, short, _ = load()
    cal = TUGMultilineTRL(line_meas=lines[:-1], line_lengths=lengths[:-1],
                          er_est=TRL_ER_EST, reflect_meas=short,
                          reflect_est=-1, switch_terms=sw)
    test = cal.apply_cal(lines[-1])
    ratio = test.s[:,1,0] / np.exp(-cal.gamma * lengths[-1])
    amp_err = 20.*np.log10(abs(ratio))
    phase_err = np.angle(ratio, deg=True)
    return {
        band: dict(n=int(m.sum()),
                   s21_mae_dB=float(abs(amp_err[m]).mean()),
                   s21_phase_mae_deg=float(abs(phase_err[m]).mean()))
        for band,m in [('0p1_6', test.f<=6e9), ('6_14', test.f>6e9)]}


def microstrip(width, h, er):
    """Common quasi-static, zero-thickness microstrip approximation (w/h>0)."""
    u=width/h
    ee = (er+1)/2 + (er-1)/2*(1/np.sqrt(1+12/u) + .04*max(0,1-u)**2)
    if u <= 1:
        z = 60./np.sqrt(ee)*np.log(8./u + .25*u)
    else:
        z = 120*np.pi/(np.sqrt(ee)*(u+1.393+.667*np.log(u+1.444)))
    return ee,z


def predict(f_hz, er=ER, h=HEIGHT_MM, width=WIDTH_MM):
    """Two ideal impedance steps. No fitted permittivity or loss parameter."""
    ee,z = microstrip(width, h, er)
    _,zref = microstrip(REF_WIDTH_MM, h, er)
    return response(f_hz, ee, z, zref)


def response(f_hz, ee, z, zref):
    theta = 2*np.pi*f_hz*LENGTH_M*np.sqrt(ee)/C0
    r = z/zref
    den = 2*np.cos(theta) + 1j*(r+1/r)*np.sin(theta)
    return 1j*(r-1/r)*np.sin(theta)/den, 2/den


def features(f, s11):
    """Peak and dip in fixed search windows, taken on the measured 50 MHz grid."""
    def pick(low, high, method):
        m=(f>=low)&(f<=high)
        a=abs(s11[m])
        j=method(a)
        return float(f[m][j]),float(a[j])
    peak, level = pick(1,3,np.argmax)
    dip, floor = pick(3,5.5,np.argmin)
    return dict(peak_GHz=peak, peak_abs=level, dip_GHz=dip, dip_abs=floor)


def run():
    import section_fem
    a,b = calibrate()
    x = a.f*1e-9
    if not np.allclose(np.diff(x), .05) or not (np.isfinite(a.s).all() and np.isfinite(b.s).all()):
        raise ValueError("Bad measurement grid or calibration")
    p11,p21 = predict(a.f)
    sections = section_fem.run(WIDTH_MM, REF_WIDTH_MM, HEIGHT_MM, ER)
    z1,z0 = [row for row in sections if row['n']==32 and row['extent_h']==48.]
    fem = response(a.f, z1['eeff'], z1['Z0_ohm'], z0['Z0_ohm'])
    curves = {'TUG':(a.s[:,0,0], a.s[:,1,0]),
              'NIST':(b.s[:,0,0], b.s[:,1,0]),
              'section_FEM':fem,
              'model':(p11,p21)}
    out = ROOT/'results'
    out.mkdir(exist_ok=True)
    with (out/'rf_sweep.csv').open('w',encoding='utf8',newline='') as f:
        w = csv.writer(f)
        w.writerow(['f_GHz']+[name+'_abs_'+s for name in curves for s in ['S11','S21']])
        for j,hz in enumerate(x):
            w.writerow([f"{hz:.2f}"]+[abs(v[j]) for pair in curves.values() for v in pair])
    stats = {}
    for name,(s11,s21) in curves.items():
        stats[name]=features(x,s11)
        for suffix,m in [('0p1_6', x<=6), ('6_14',(x>6)&(x<=14))]:
            for s,v in [('S11',s11),('S21',s21)]:
                ref=curves['TUG'][0 if s=='S11' else 1]
                stats[name][f'{s}_mag_mae_{suffix}']=float(np.mean(abs(abs(v[m])-abs(ref[m]))))
            stats[name][f'points_{suffix}']=int(m.sum())
    for er in [4.,4.6]:
        stats[f'eps_{er}']=features(x,predict(a.f,er=er)[0])
    stats["held_out_50mm"]=held_out_line()
    (out/'rf_summary.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n', encoding='utf8')
    print(json.dumps(stats,indent=2))
    return stats


if __name__=='__main__':
    run()
