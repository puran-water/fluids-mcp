"""Compile the shared expression graph to Python closures, for callers that evaluate the same expression many times
(an ODE right-hand side inside a parameter fit). The arithmetic is :func:`process_chemistry_reference.evaluator.evaluate`
op for op, without the per-call tree walk; ``tests/test_compiled.py`` holds every op to the evaluator. Domain guards are
the evaluator's (a Monod or inhibition denominator <= 0, a smoothing epsilon <= 0, log of a non-positive number and a
negative activity raise :class:`ExpressionDomainError`); a missing symbol raises KeyError at call time.
"""
from __future__ import annotations
import math
from typing import Callable, Mapping
from puran_mcp_support.schema.expression import Binary, Constant, Expression, Nary, SaturationRatio, Symbol, Unary
from .evaluator import ExpressionDomainError
__all__ = ['compile_expression']
Compiled = Callable[[Mapping[str, float]], float]

def _monod(a: float, b: float) -> float:
    d = a + b
    if d <= 0:
        raise ExpressionDomainError('Monod denominator must be positive')
    return a / d

def _inhibition(a: float, b: float) -> float:
    d = a + b
    if d <= 0:
        raise ExpressionDomainError('inhibition denominator must be positive')
    return b / d

def _smooth_positive(a: float, eps: float) -> float:
    if eps <= 0:
        raise ExpressionDomainError('smoothing epsilon must be positive')
    return 0.5 * (a + math.sqrt(a * a + eps * eps))

def _log(a: float) -> float:
    if a <= 0:
        raise ExpressionDomainError('log operand must be positive')
    return math.log(a)

def compile_expression(expression: Expression) -> Compiled:
    """A closure ``f(symbols) -> float`` equal to ``evaluate(expression, symbols)``."""
    if isinstance(expression, Constant):
        value = float(expression.value)
        return lambda s: value
    if isinstance(expression, Symbol):
        name = expression.name

        def symbol(s, _n=name):
            v = float(s[_n])
            if not math.isfinite(v):
                raise ExpressionDomainError(f'symbol {_n!r} is non-finite')
            return v
        return symbol
    if isinstance(expression, Unary):
        inner = compile_expression(expression.value)
        if expression.op == 'exp':
            return lambda s: math.exp(inner(s))
        if expression.op == 'log':
            return lambda s: _log(inner(s))
        raise ValueError(f'unknown unary op {expression.op!r}')
    if isinstance(expression, Binary):
        left, right = (compile_expression(expression.left), compile_expression(expression.right))
        op = {'power': lambda a, b: a ** b, 'monod': _monod, 'noncompetitive_inhibition': _inhibition, 'smooth_positive': _smooth_positive}.get(expression.op)
        if op is None:
            raise ValueError(f'unknown binary op {expression.op!r}')
        return lambda s: op(left(s), right(s))
    if isinstance(expression, Nary):
        parts = [compile_expression(v) for v in expression.values]
        if expression.op == 'add':
            return lambda s: sum((p(s) for p in parts))
        if expression.op == 'multiply':

            def product(s):
                out = 1.0
                for p in parts:
                    out *= p(s)
                return out
            return product
        if expression.op == 'smooth_minimum':
            if len(parts) != 3:
                raise ExpressionDomainError('smooth_minimum requires left, right, epsilon>0')
            a, b, e = parts

            def smin(s):
                x, y, eps = (a(s), b(s), e(s))
                if eps <= 0:
                    raise ExpressionDomainError('smooth_minimum requires left, right, epsilon>0')
                return 0.5 * (x + y - math.sqrt((x - y) ** 2 + eps ** 2))
            return smin
        raise ValueError(f'unknown n-ary op {expression.op!r}')
    if isinstance(expression, SaturationRatio):
        acts = {sp: compile_expression(expression.activities[sp]) for sp in expression.stoichiometry if sp in expression.activities}
        missing = [sp for sp in expression.stoichiometry if sp not in acts]
        k = compile_expression(expression.equilibrium_constant)
        stoich = dict(expression.stoichiometry)

        def ratio(s):
            if missing:
                raise KeyError(f'missing activity expression for {missing[0]!r}')
            iap = 1.0
            for sp, c in stoich.items():
                a = acts[sp](s)
                if a < 0:
                    raise ExpressionDomainError(f'activity {sp!r} is negative')
                iap *= a ** c
            kv = k(s)
            if kv <= 0:
                raise ExpressionDomainError('equilibrium constant must be positive')
            return iap / kv
        return ratio
    raise TypeError(f'unsupported expression type {type(expression).__name__}')
