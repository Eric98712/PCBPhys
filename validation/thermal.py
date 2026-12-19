"""Reconstruction of Adam & Brooks, TRM case study 2 (2016), Tables 1 and 2.

A deliberately small two-surface model, not TRM. Parameters are the same for all
four conditions. No measured temperatures enter the forward problem. SI units.
"""
from pathlib import Path
from functools import lru_cache
import csv
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import factorized

ROOT = Path(__file__).resolve().parent
MIL = 25.4e-6
MM = 1e-3
TA = 25.0
TK = TA + 273.15
BOARD_X, BOARD_Y = 165., 53.   # mm
MID = BOARD_X / 2
SPAN = 76.2                    # mm, each half
YT = {27: 39., 200: 28.}       # approximate from figure 3
H = 60 * MIL
CU_T = (2.1 * MIL, 2.9 * MIL)
K_XY, K_Z, K_CU = .679, .512, 390.
RHO20, TCR = 1.75e-8, .00395
SIGMA, EPS = 5.670374419e-8, .95
VIA_D = 10 * MIL
VIA_PAD = .4                   # mm, fixed effective contact footprint
WALL = 35.e-6                  # nominal 1 oz plating, not microsection data
H_CONV = 6.                    # W/(m² K), model scenario, no fit


def axis(stops, step):
    """Grid cells align exactly with each trace edge and the via contact."""
    pts = sorted(set(stops))
    return np.r_[np.concatenate([
        np.linspace(a, b, max(1, int(np.ceil((b-a)/step))), endpoint=False)
        for a, b in zip(pts, pts[1:])]), pts[-1]]


def laplacian(n, edges):
    """Symmetric conservative heat exchange, with conductances in W/K."""
    a, b, g = (np.concatenate([e[j].ravel() for e in edges]) for j in range(3))
    return coo_matrix((np.r_[g, g, -g, -g],
                       (np.r_[a, b, a, b], np.r_[a, b, b, a])),
                      shape=(n, n)).tocsc()


@lru_cache(maxsize=1)
def grid(step, wall):
    # The dielectric's in-plane conductance is split between top/bottom faces.
    # Copper half-traces meet a shared thermal footprint over the hole.
    half = VIA_PAD / 2
    xs = [0., MID-SPAN, MID-half, MID, MID+half, MID+SPAN, BOARD_X]
    ys = [0., BOARD_Y]
    for w, y in YT.items():
        for h in [half, w * MIL / (2*MM)]:
            ys += [y-h, y+h]
    xf, yf = axis(xs, step), axis(ys, step)
    x, y = np.meshgrid((xf[1:]+xf[:-1])/2, (yf[1:]+yf[:-1])/2)
    dx, dy = np.diff(xf)[None, :]*MM, np.diff(yf)[:, None]*MM
    area = dx * dy
    idx = np.arange(2*x.size).reshape(2, *x.shape)
    kg = np.full(idx.shape, K_XY*H/2)
    gz = area * K_Z/H
    sources, probes = {}, {}
    barrel = np.pi*(VIA_D*wall + wall**2)
    for w, center in YT.items():
        width = w * MIL
        probe = (abs(y-center)<half) & (abs(x-MID)<half)
        area_frac = area * probe / (VIA_PAD*MM)**2
        assert np.isclose(area_frac.sum(), 1.)
        gz += area_frac * K_CU*barrel/H
        top = (x>=MID-SPAN) & (x<MID)
        bot = (x>=MID) & (x<MID+SPAN)
        in_trace = abs(y-center) < width/(2*MM)
        src = np.zeros_like(kg)
        for layer, (span, t) in enumerate(zip((top, bot), CU_T)):
            strip = in_trace & span
            kg[layer] += (strip | probe)*K_CU*t
            src[layer] = RHO20 * area * strip / (width**2 * t)
            src[layer] += area_frac * RHO20*H/barrel/2
        analytic_r = RHO20*(SPAN*MM/width * sum(1/t for t in CU_T) + H/barrel)
        assert np.isclose(src.sum(), analytic_r, rtol=1e-10, atol=1e-14)
        sources[w] = src.ravel()
        probes[w] = (center, area_frac)
    gx = dy / (.5*dx[:, :-1]/kg[:, :, :-1] + .5*dx[:, 1:]/kg[:, :, 1:])
    gy = dx / (.5*dy[:-1]/kg[:, :-1, :] + .5*dy[1:]/kg[:, 1:, :])
    K = laplacian(idx.size, [(idx[:, :, :-1], idx[:, :, 1:], gx),
                              (idx[:, :-1, :], idx[:, 1:, :], gy),
                              (idx[0], idx[1], gz)])
    # Constant reference operator for fixed-point iterations, all cases share it.
    exposed = np.tile(area.ravel(), 2)
    h0 = 14.
    solve = factorized(K+diags(exposed*h0, format='csc'))
    return x,y,K,exposed,h0,solve,sources,probes


def solve_case(width, amps, step=1., h=H_CONV, wall=WALL, temp_rho=True):
    if width not in YT or not (step > 0 and h >= 0 and wall > 0 and amps >= 0):
        raise ValueError("Invalid thermal scenario")
    x,y,K,area,h0,solve,sources,probes = grid(step, wall)
    src = sources[width] * amps**2
    rise = np.zeros_like(src)

    def terms(u):
        q = src*(1+TCR*((u if temp_rho else 0.)+TA-20.))
        cooling = area*(h*u + EPS*SIGMA*((TK+u)**4 - TK**4))
        return q,cooling

    for it in range(120):
        q,loss = terms(rise)
        updated = solve(q + area*h0*rise - loss)
        if not np.isfinite(updated).all() or np.max(np.abs(updated))>500:
            raise ValueError("Outside the thermal model operating range")
        change = np.max(np.abs(updated-rise))
        rise = updated
        if change < 2.e-7:
            break
    else:
        raise RuntimeError("No thermal convergence")
    q,loss = terms(rise)
    residual = np.linalg.norm(K@rise+loss-q, ord=1)/max(q.sum(), 1.e-16)
    power_err = abs(q.sum()-loss.sum())/max(q.sum(), 1.e-16)
    if max(residual, power_err)>1.e-6:
        raise RuntimeError("Heat balance check failed")
    t = rise.reshape(2,*x.shape) + TA
    center,footprint = probes[width]
    # Interpolate at the top trace 2/3 from its feed. No thermocouple loading.
    from scipy.interpolate import RegularGridInterpolator
    interp = RegularGridInterpolator((y[:,0], x[0]), t[0])
    trace = float(interp([[center, MID-SPAN/3]])[0])
    via = float(np.sum(footprint*t[0]))
    return dict(trace_C=trace, via_C=via, joule_W=float(q.sum()), nodes=rise.size,
                iterations=it+1, energy_rel=float(power_err), residual_l1=float(residual))


def rows():
    with (ROOT/'measurements'/'thermal.csv').open(encoding='utf8') as f:
        yield from csv.DictReader(f)


def run():
    out = []
    cases = list(rows())
    scenarios = [
        ('coarse',2.,6.,WALL,True),('medium',1.,6.,WALL,True),
        ('fine',.5,6.,WALL,True),('h4',1.,4.,WALL,True),('h8',1.,8.,WALL,True),
        ('cold_rho',1.,6.,WALL,False),('wall_20um',1.,6.,20e-6,True)]
    for name,step,h,wall,temp_rho in scenarios:
        for row in cases:
            p = solve_case(int(row['width_mil']),float(row['current_A']),step,h,wall,temp_rho)
            d = dict(scenario=name, step_mm=step, h_conv=h, wall_um=round(wall*1e6,5), **row, **p)
            for loc in ('trace','via'):
                d[loc+'_error_K'] = p[loc+'_C'] - float(row['measured_'+loc+'_C'])
            out.append(d)
            print(f"{name:12s} {row['case']}   trace {p['trace_C']:6.2f} C    via {p['via_C']:6.2f} C    {p['joule_W']:.3f} W    residual {p['residual_l1']:.1e}", flush=True)
    results = ROOT/'results'
    results.mkdir(exist_ok=True)
    with (results/'thermal.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    grid.cache_clear()
    return out


if __name__=='__main__':
    run()
