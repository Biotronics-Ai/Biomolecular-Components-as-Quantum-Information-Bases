import unittest, math
import numpy as np
from precise_models import *
from optimize import optical_prediction,spectral_moment,directional_ratio
class ExactTransmissionTests(unittest.TestCase):
    def test_bounds_and_threshold(self):
        for E in np.geomspace(.00001,10,80):
            for m in (MH,MD):
                for p in (square_probability(E,.6,.7,m),eckart_probability(E,.6,.2,m,.1)):
                    self.assertTrue(0<=p<=1)
        V=.6;L=.7
        exact=1/(1+MH*EC*V*(L*A)**2/(2*hbar*hbar))
        self.assertAlmostEqual(square_probability(V,V,L,MH),exact,14)
        for s in [-1,1]: self.assertAlmostEqual(square_probability(V+s*1e-9,V,L,MH),exact,7)
    def test_rectangular_independent_formula(self):
        E,V,L=.51,.69,.66
        q=L*A*math.sqrt(2*MH*EC*(V-E))/hbar
        ref=1/(1+V**2*math.sinh(q)**2/(4*E*(V-E)))
        self.assertAlmostEqual(square_probability(E,V,L,MH),ref,14)
    def test_eckart_symmetric_formula(self):
        E,V,L=.45,.6,.22
        u=2*math.pi*L*A*math.sqrt(2*MH*EC*E)/hbar
        z=2*MH*EC*4*V*(L*A)**2/hbar**2-.25
        ref=(math.cosh(2*u)-1)/(math.cosh(2*u)+math.cosh(2*math.pi*math.sqrt(z)))
        self.assertAlmostEqual(eckart_probability(E,V,L,MH),ref,12)
    def test_independent_ode(self):
        for E in [.25,.45,.65,.85]:
            for mass in [MH,MD]:
                a=eckart_probability(E,.77,.23,mass,.16)
                b=eckart_ode_probability(E,.77,.23,mass,.16)
                self.assertLess(abs(a/b-1),1e-6)
    def test_detailed_balance(self):
        T=298.15;V=.76;L=.23;d=.16
        for m in [MH,MD]:
            kf=thermal_rate('eckart',V,L,m,T,d)
            kr=thermal_rate('eckart',V-d,L,m,T,-d)
            self.assertAlmostEqual(kf/kr/math.exp(-d*EC/(KB*T)),1,9)
    def test_quadrature_convergence(self):
        for shape,V,L,d in [('square',.55,.7,0),('eckart',.77,.23,.16)]:
            for m in [MH,MD]:
                a=thermal_rate(shape,V,L,m,298.15,d,epsrel=1e-8,tail=80.)
                b=thermal_rate(shape,V,L,m,298.15,d,epsrel=1e-11,tail=110.)
                self.assertLess(abs(a/b-1),1e-7)
    def test_calibration_reconstruction(self):
        V,L=fit_shared('eckart',298.15,.1,2800.,909.,.16)
        self.assertAlmostEqual(mix_rate('eckart',V,L,298.15,.1,.16)/2800,1,7)
        self.assertAlmostEqual(exchange_rate('eckart',V,L,MD,298.15,.16)/909,1,7)
    def test_isotope_split_calibration(self):
        T=298.15;dh=delta_from_population(.0017,T);dd=delta_from_population(.0016,T)
        V,L,_=isotope_split_fit(T,.1,2800,909,dh,dd)
        kh=exchange_rate('eckart',V,L,MH,T,dh);kd=exchange_rate('eckart',V,L,MD,T,dd)
        self.assertAlmostEqual((.9*kh+.1*kd)/2800,1,7)
        self.assertAlmostEqual(kd/909,1,7)
    def test_predictor_inputs_only(self):
        k,p,_=isotope_split_transfer(298.15,.1,2800,909,6400,.0017,.0016,.0012,True)
        self.assertGreater(k,0);self.assertTrue(0<p<1)
        self.assertAlmostEqual(p,1/(1+(.0017/(1-.0017))/(.0016/(1-.0016))*((1-.0012)/.0012)),12)
    def test_optical_and_directional(self):
        self.assertAlmostEqual(optical_prediction(.176,.106,.106),.176,14)
        self.assertGreater(spectral_moment(327,5500),0)
        k,p=directional_ratio(2800,909,2800,.0017,.0016,.0017)
        self.assertAlmostEqual(k,909,10);self.assertAlmostEqual(p,.0016,12)

if __name__=='__main__':unittest.main()
