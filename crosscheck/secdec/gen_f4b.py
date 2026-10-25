"""pySecDec packages for F4b integrals incl. ISP numerators: python3 gen_f4b.py NAME order i1,...,i10"""
import sys
if __name__ == '__main__':
    from pySecDec.loop_integral import loop_package, LoopIntegralFromPropagators
    name = sys.argv[1]; order = int(sys.argv[2]); pw = [int(x) for x in sys.argv[3].split(',')]
    props = ['lA**2-msq', '(lA+k1)**2-msq', '(lA+k1+k2)**2-msq', 'lB**2-msq', '(lB+k1+k2)**2-msq',
             'k1**2', 'k2**2', '(k1+k2)**2', '(lA+lB)**2', '(lB+k1)**2']
    li = LoopIntegralFromPropagators(loop_momenta=['lA', 'lB', 'k1', 'k2'], propagators=props, powerlist=pw,
                                     replacement_rules=[], dimensionality='4-2*eps', Feynman_parameters='x')
    loop_package(name=name, loop_integral=li, real_parameters=['msq'], requested_orders=[order],
                 decomposition_method='geometric', contour_deformation=False, form_work_space='500M', form_threads=2)
