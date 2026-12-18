"""Carry a producer-owned capture through pure helper calls, without global mutation."""
from __future__ import annotations
from contextlib import contextmanager
from contextvars import ContextVar
_ACTIVE = ContextVar('calculation_trace', default=None)

@contextmanager
def capture(trace):
    token = _ACTIVE.set(trace)
    try:
        yield trace
    finally:
        _ACTIVE.reset(token)

def unrecorded_step(step_id, calculator, **metadata):
    """Evaluate the native operation when a reusable thermal routine has no capture callback."""
    return calculator()

def step(step_id, calculator, **metadata):
    """The helper's expression executes once, whether capture is requested or not."""
    trace = _ACTIVE.get()
    if trace is None:
        return calculator()
    return trace.step(step_id, calculator, **metadata)

def trace_for(family):
    """Return the matching producer trace for a helper that accepts an explicit trace."""
    trace = _ACTIVE.get()
    if trace is not None and trace.family == family:
        return trace
    return None

def current_family():
    """Identify the enclosing calculation for helper presentation; never choose a method."""
    trace = _ACTIVE.get()
    return trace.family if trace is not None else None
