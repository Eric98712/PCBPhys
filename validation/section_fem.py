"""Independent quasi-static microstrip cross-section in scikit-fem.

Zero thickness perfect strip at 1 V, ground at 0 V. Solve half of the
symmetric cross-section. Natural zero flux on the symmetry, top and far side
boundaries. Probe both mesh refinement and artificial boundary truncation.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.constants import epsilon_0, c
from skfem import MeshTri, Basis, ElementTriP1, asm, solve, condense
from skfem.models.poisson import laplace

ROOT = Path(__file__).resolve().parent


def electrostatics(x, y, half_width, er):
    """Coordinates normalized by substrate thickness. Returns C' in F/m."""
    mesh=MeshTri.init_tensor(x, y)
    basis=Basis(mesh, ElementTriP1())
    xn,yn=basis.doflocs
    trace=np.where((abs(yn-1.)<1.e-11) & (xn<=half_width+1.e-11))[0]
    ground=np.where(yn==0)[0]
    fixed=np.r_[trace,ground]
    if min(trace.size,ground.size)<2:
        raise RuntimeError("Missing terminal")
    potential=np.zeros(basis.N)
    potential[trace]=1.
    inside=mesh.elements_satisfying(lambda v: v[1]<1.)
    # Element partition follows the dielectric/air interface exactly.
    matrix=asm(laplace,basis) + (er-1.)*asm(laplace,basis.with_elements(inside))
    v=solve(*condense(matrix,np.zeros(basis.N),x=potential,D=fixed))
    flux=matrix@v
    # Symmetry factor two. Energy and ground charge must match strip charge.
    cap=2.*epsilon_0*(v@flux)
    charge_rel=abs(flux[trace].sum()+flux[ground].sum())/abs(flux[trace].sum())
    if charge_rel>1.e-7 or cap<=0 or not np.isfinite(cap):
        raise ValueError('Unbalanced charge or invalid stored energy')
    return float(cap),basis.N,float(charge_rel)


def extract(width_mm,h_mm,er,n=24,extent=24.):
    # Mesh refinement at the conductor edge uses a quadratic map. Additional
    # outer strips double in size with fixed cell count per shell.
    a=.5*width_mm/h_mm
    if not (a>0 and er>0 and extent>max(a,1) and n>=4):
        raise ValueError('Invalid section')
    u=np.linspace(0.,1.,n+1)
    def axis(edge):
        pts=list(edge*(1.-(1.-u)**2))
        pts.extend(edge+u[1:]**2)
        outer=edge+1.
        while outer<extent:
            nxt=min(2*outer,extent)
            pts.extend(np.linspace(outer,nxt,n//2+1)[1:])
            outer=nxt
        return np.array(pts)
    x,y=axis(a),axis(1.)
    air,_,ra=electrostatics(x,y,a,1.)
    loaded,nodes,rb=electrostatics(x,y,a,er)
    return dict(width_mm=width_mm,n=n,extent_h=extent,nodes=nodes,
                C_air_pF_m=air*1e12,C_loaded_pF_m=loaded*1e12,
                eeff=loaded/air,Z0_ohm=1./(c*np.sqrt(air*loaded)),
                charge_rel=max(ra,rb))


def run(width_mm,ref_width_mm,height_mm,er):
    rows=[]
    for n,extent in [(8,24.),(16,24.),(32,24.),(32,12.),(32,48.)]:
        for width in [width_mm,ref_width_mm]:
            rows.append(extract(width,height_mm,er,n=n,extent=extent))
    result=ROOT/'results'
    result.mkdir(exist_ok=True)
    with (result/'section_fem.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__=='__main__':
    from rf import WIDTH_MM,REF_WIDTH_MM,HEIGHT_MM,ER
    for record in run(WIDTH_MM,REF_WIDTH_MM,HEIGHT_MM,ER):
        print(record)
