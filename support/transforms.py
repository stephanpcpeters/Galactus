"""Coordinate transformations"""


import warnings

from numpy import array, take, eye, triu, transpose, dot
from numpy import empty_like, sqrt, cos, sin, arcsin, arctanh, tanh

def _internal2external_func(bounds):
    """
Make a function which converts between internal (unconstrained) and
external (constrained) parameters.
"""
    ls = [_internal2external_lambda(b) for b in bounds]

    def convert_i2e(xi):
        xe = empty_like(xi)
        xe[:] = [l(p) for l, p in zip(ls, xi)]
        return xe

    return convert_i2e


def _internal2external_lambda(bound):
    """
Make a lambda function which converts a single internal (uncontrained)
parameter to a external (constrained) parameter.
"""
    a, b = bound
    upper = max([a,b])
    lower = min([a,b])

    def f(x):
        a = (tanh(x)+1)/2*(upper-lower)+lower
        return a

    if lower is None and upper is None: # no constraints
        return lambda x: x
    elif upper is None: # only lower bound
        return lambda x: lower - 1. + sqrt(x * x + 1.)
    elif lower is None: # only upper bound
        return lambda x: upper + 1. - sqrt(x * x + 1.)
    else:
        return f


def _external2internal_func(bounds):
    """
Make a function which converts between external (constrained) and
internal (unconstrained) parameters.
"""
    ls = [_external2internal_lambda(b) for b in bounds]

    def convert_e2i(xe):
        xi = empty_like(xe)
        xi[:] = [l(p) for l, p in zip(ls, xe)]
        return xi

    return convert_e2i


def _external2internal_lambda(bound):
    """
Make a lambda function which converts an single external (constrained)
parameter to a internal (unconstrained) parameter.
"""
    a, b = bound
    upper = max([a,b])
    lower = min([a,b])

    def f(x):
        a = 0.01
        if x > (upper-a):
            x = upper - a
        elif x < (lower+a):
            x = lower + a

        a = arctanh(2*(x-lower)/(upper-lower) - 1)
        return a

    if lower is None and upper is None: # no constraints
        return lambda x: x
    elif upper is None: # only lower bound
        return lambda x: sqrt((x - lower + 1.) ** 2 - 1)
    elif lower is None: # only upper bound
        return lambda x: sqrt((upper - x + 1.) ** 2 - 1)
    else:
        return f
        
