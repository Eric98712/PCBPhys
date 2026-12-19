"""Offline replay, physical sanity checks and deterministic regression checks.

These tests exercise implementation and reference data handling. They cannot
certify hardware, an unseen stackup, absolute temperatures or an EMC limit.
"""
import sys
import json
import unittest
from pathlib import Path
from importlib.metadata import version
import numpy as np
import thermal as th
import kelvin
import rf
import section_fem

ROOT=Path(__file__).resolve().parent


class TestThermal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out=th.run()

    @classmethod
    def tearDownClass(cls):
        th.grid.cache_clear()

    def test_isothermal_no_source(self):
        point=th.solve_case(27,0,2.)
        for key in ('trace_C','via_C'):
            self.assertAlmostEqual(point[key],th.TA,places=10)

    def test_positive_symmetric_conservation(self):
        _,_,k,area,_,_,_,_=th.grid(2.,th.WALL)
        self.assertAlmostEqual(float(area.sum()),2*.165*.053,places=11)
        self.assertLess(np.max(abs((k-k.T).data), initial=0),1.e-12)
        self.assertLess(np.max(abs(k@np.ones(k.shape[0]))),1.e-12)
        self.assertTrue((k.diagonal()>0).all())
        offdiag=k.tocoo()
        self.assertTrue((offdiag.data[offdiag.row!=offdiag.col]<=0).all())
        self.assertTrue(all(row['energy_rel']<1e-6 and row['residual_l1']<1e-6
                            for row in self.out))

    def test_conductance_chain(self):
        # Four nodes, one watt, three thermal resistances in series, T3=0.
        r=np.array([2.,5.,1.])
        g=th.laplacian(4,[(np.arange(3),np.arange(1,4),1/r)])
        t=np.linalg.solve(g[:3,:3].toarray(),[1.,0.,0.])
        np.testing.assert_allclose(t,[8.,6.,1.], rtol=1.e-10)

    def test_cold_resistance(self):
        # One uniformly loaded segment on each face plus the plated barrel.
        for r in self.out:
            if r['scenario']!='cold_rho':
                continue
            w=int(r['width_mil'])*th.MIL
            area=np.pi*((th.VIA_D/2+th.WALL)**2-(th.VIA_D/2)**2)
            length=3*.0254
            resistance=(length/w*(1/th.CU_T[0]+1/th.CU_T[1])+th.H/area)
            resistance*=th.RHO20*(1+th.TCR*(th.TA-20))
            self.assertAlmostEqual(r['joule_W'],resistance*float(r['current_A'])**2,places=9)

    def test_mesh_changes_decrease(self):
        def tmp(s,col):
            return np.array([r[col] for r in self.out if r['scenario']==s])
        for col in ('via_C','trace_C'):
            a,b,c=(tmp(s,col) for s in ('coarse','medium','fine'))
            self.assertTrue((abs(c-b)<abs(b-a)).all())

    def test_thermal_records(self):
        fine=[r for r in self.out if r['scenario']=='fine']
        self.assertEqual(len(fine),4)
        # These values are regression targets for this approximation only.
        np.testing.assert_allclose([r['via_C'] for r in fine],
                                   [64.3210,110.6909,29.8873,41.2876],atol=.002,rtol=0)
        self.assertTrue(all((r['via_C']-r['trace_C']) *
                            (float(r['measured_via_C'])-float(r['measured_trace_C']))>0
                            for r in fine))


class TestKelvin(unittest.TestCase):
    def test_table(self):
        q=kelvin.run()
        self.assertEqual(len(q),10)
        d={(row['footprint'],row['sense']):row['signed_delta_uohm'] for row in q}
        self.assertEqual(d['D','X'],3.)
        self.assertEqual(d['main','no_kelvin'],114.)
        self.assertEqual(d['C','X']-d['C','Y'],5.)


class TestRF(unittest.TestCase):
    def test_parallel_plates(self):
        # Full-width strip, symmetry doubles the width from 3h to 6h.
        cap,_,res=section_fem.electrostatics(np.linspace(0,3,12),
                                            np.linspace(0,2,15),3.,4.3)
        self.assertLess(res,1e-10)
        self.assertAlmostEqual(cap/section_fem.epsilon_0,6.*4.3,places=9)

    def test_air_substrate(self):
        row=section_fem.extract(.88,1.6,1.,n=8)
        self.assertAlmostEqual(row['eeff'],1.,places=11)

    def test_lossless_limits(self):
        f=np.linspace(0,14e9,301)
        a,b=rf.predict(f)
        np.testing.assert_allclose(abs(a)**2+abs(b)**2,1.,atol=2.e-14,rtol=0)
        self.assertEqual(a[0],0j)
        self.assertEqual(b[0],1+0j)
        a,b=rf.predict(f,width=rf.REF_WIDTH_MM)
        np.testing.assert_allclose(abs(a),0.,atol=1.e-14)

    def test_analytical_quarter_wave(self):
        ee,z1=rf.microstrip(rf.WIDTH_MM,rf.HEIGHT_MM,rf.ER)
        _,z0=rf.microstrip(rf.REF_WIDTH_MM,rf.HEIGHT_MM,rf.ER)
        fq=rf.C0/(4*np.sqrt(ee)*rf.LENGTH_M)
        self.assertAlmostEqual(abs(rf.predict(fq)[0]),(z1*z1-z0*z0)/(z1*z1+z0*z0),places=12)

    def test_replay(self):
        s=rf.run()
        for name in ('TUG','NIST'):
            self.assertAlmostEqual(s[name]['peak_GHz'],2.1,places=7)
            self.assertAlmostEqual(s[name]['dip_GHz'],4.15,places=7)
        self.assertAlmostEqual(s['model']['S11_mag_mae_0p1_6'],.0349041,places=5)
        self.assertAlmostEqual(s['model']['S11_mag_mae_6_14'],.1483394,places=5)
        self.assertAlmostEqual(s['held_out_50mm']['0p1_6']['s21_mae_dB'],.022991,places=5)


if __name__=='__main__':
    dst=ROOT/'results'
    dst.mkdir(exist_ok=True)
    res=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__]))
    log=dict(test_count=res.testsRun,ok=res.wasSuccessful(),python=sys.version.split()[0],
             libraries={p:version(p) for p in ['numpy','scipy','scikit-rf','scikit-fem','pandas']},
             scope='Numerical and replay regression only. No hardware certification.')
    (dst/'checks.json').write_text(json.dumps(log,indent=2)+'\n',encoding='utf8')
    if not res.wasSuccessful():
        raise SystemExit(1)
    try:
        import plot_results
        plot_results.plot()
    except ImportError:
        print('Matplotlib unavailable. Skipping optional chart.')
