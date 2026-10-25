"""pySecDec packages for F4a integrals: python3 gen_f4a.py NAME order i1,...,i8"""
import sys
if __name__ == '__main__':
    from pySecDec.loop_integral import loop_package, LoopIntegralFromPropagators
    name = sys.argv[1]; order = int(sys.argv[2]); pw = [int(x) for x in sys.argv[3].split(',')]
    props = ['lA**2-msq', '(lA+k1)**2-msq', 'lB**2-msq', '(lB+k2)**2-msq', '(lB+k1+k2)**2-msq',
             'k1**2', 'k2**2', '(k1+k2)**2']
    li = LoopIntegralFromPropagators(loop_momenta=['lA', 'lB', 'k1', 'k2'], propagators=props, powerlist=pw,
                                     replacement_rules=[], dimensionality='4-2*eps', Feynman_parameters='x')
    loop_package(name=name, loop_integral=li, real_parameters=['msq'], requested_orders=[order],
                 decomposition_method=sys.argv[4] if len(sys.argv) > 4 else "geometric", contour_deformation=False, form_work_space='500M', form_threads=2)
