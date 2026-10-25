# pySecDec normalisation calibration: two-loop vacuum sunset with masses (1, 1, 0); analytic value
# J = int d^Dk d^Dl/(i pi^{D/2})^2 1/((k^2-1)(l^2-1)(k-l)^2) = -V_E(1,1,1) (see src/test_banana.py).
import sys
if __name__ == '__main__':
    from pySecDec.loop_integral import loop_package, LoopIntegralFromPropagators
    li = LoopIntegralFromPropagators(loop_momenta=['k', 'l'], propagators=['k**2-msq', 'l**2-msq', '(k-l)**2'],
                                     powerlist=[1, 1, 1], replacement_rules=[], dimensionality='4-2*eps',
                                     Feynman_parameters='x')
    loop_package(name='CAL', loop_integral=li, real_parameters=['msq'], requested_orders=[2],
                 decomposition_method='geometric', contour_deformation=False, form_threads=1)
