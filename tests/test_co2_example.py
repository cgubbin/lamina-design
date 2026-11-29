"""Independent controls for the experiment's target and optical reference."""
import importlib.util
import unittest
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('co2',Path(__file__).parents[1]/'examples/co2_filter.py')
co2=importlib.util.module_from_spec(spec);spec.loader.exec_module(co2)
class TargetTests(unittest.TestCase):
    def test_both_target_bands_and_zero_stopband(self):
        nu=np.arange(450.,3966.1,4.)
        absorbance=np.exp(-((nu-667.)/15.)**2)+2*np.exp(-((nu-2350.)/20.)**2)+0.01
        grid=np.arange(500.,3950.1,0.5);target=co2.target(grid,np.column_stack([nu,absorbance]))
        stop=np.ones(len(grid),bool)
        for lo,hi in co2.BANDS:
            mask=(grid>=lo)&(grid<=hi);stop&=~mask;self.assertGreater(max(target[mask]),0.999)
        self.assertTrue(np.all(target[stop]==0.));self.assertAlmostEqual(sum(co2.weights(grid)),1.)
    def test_independent_reference_recovers_empty_index_contrast(self):
        nu=np.linspace(500.,3950.,53)
        t=co2.reference_transmission(nu,[0.7,1.1],[1.,1.])
        self.assertLess(max(abs(t-1.)),2e-14)
    def test_metrics_expose_leakage(self):
        nu=np.arange(500.,3950.1,0.5);target=np.zeros_like(nu)
        for lo,hi in co2.BANDS:target[(nu>=lo)&(nu<=hi)]=1.
        metrics=co2.metrics(nu,np.ones_like(nu),target)
        self.assertEqual(metrics['out_of_band_max'],1.)
        self.assertAlmostEqual(metrics['out_of_band_mean'],1.)
if __name__=='__main__':unittest.main()
