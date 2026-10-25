"""Feynman-rule building blocks for fl2 (conventions ../../conventions.md, all leptons Q = -1, Feynman gauge).
Element constants exclude the coupling e (one factor e per QED vertex is factored out by the caller):
  QED vertex  -i e Q gamma^a  ->  -i Q = +i ;  fermion propagator  i(k+m)/(k^2-M^2) ;  photon  -i g/k^2."""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import fl2

def qed(idx):
    return fl2.Vtx([((Fr(0), Fr(1)), [('i', idx, 0)], [])], name='qed:' + idx)

def qed_ext(idx, flag=0):
    """external-photon QED vertex (index idx, flag 1 = barred)"""
    return fl2.Vtx([((Fr(0), Fr(1)), [('i', idx, flag)], [])], name='qedext:' + idx)

def prop(mom, mphys=None):
    return fl2.Prop(mom, aux=1, mphys=mphys)

def ph(a, b, mom, kind='qed'):
    return fl2.Photon(a, b, mom, kind)

def mom(**kw):
    return {k: v for k, v in kw.items() if v}
