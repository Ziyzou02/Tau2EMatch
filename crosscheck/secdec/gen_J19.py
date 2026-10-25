# pySecDec package for the F4a master j[F4a,1,1,1,1,1,0,1,1,0,0] (bubble x kite), Minkowski propagators,
# M = 1, Euclidean vacuum (no contour deformation).  Normalisation: pySecDec's default
# ((-1)^{N_nu} ... ) is checked separately against an analytic tadpole product (secdec/gen_cal.py).
import sys
if __name__ == '__main__':
  from pySecDec.loop_integral import loop_package, LoopIntegralFromPropagators
  li = LoopIntegralFromPropagators(
      loop_momenta=['lA', 'lB', 'k1', 'k2'],
      propagators=['lA**2-msq', '(lA+k1)**2-msq', 'lB**2-msq', '(lB+k2)**2-msq', '(lB+k1+k2)**2-msq',
                   'k1**2', 'k2**2', '(k1+k2)**2'],
      powerlist=[1, 1, 1, 1, 1, 0, 1, 1],
      replacement_rules=[],
      dimensionality='4-2*eps',
      Feynman_parameters='x')
  loop_package(name='J19', loop_integral=li, real_parameters=['msq'], requested_orders=[int(sys.argv[1]) if len(sys.argv) > 1 else 0],
               decomposition_method='geometric', contour_deformation=False, form_work_space='500M', form_threads=2)
