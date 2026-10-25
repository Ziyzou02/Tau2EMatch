"""Exact BMHV trace shortcuts for the shared crosscheck Dirac engine.

Callers install the wrappers explicitly. An odd number of ordinary gamma
slots has zero closed trace because gamma5 contains four barred gammas.
The bounded ordinary-trace cache includes the full barred-index state.
"""

# Imports

from __future__ import annotations

from functools import lru_cache, wraps


# Functions

def make_odd_trace_guard(original_trace_closed, gamma5=("g5",)):
    """Return a guard; callers explicitly choose whether/where to install it.

    Only materialized i/v gamma slots are recognized. Any unfamiliar input
    is forwarded unchanged. Even words are always forwarded unchanged.
    No Dirac polynomial is memoized, and no global barred-index state is read.
    """
    statistics = {"odd_words_skipped": 0, "words_forwarded": 0}

    @wraps(original_trace_closed)
    def guarded(slots):
        if isinstance(slots, (tuple, list)):
            recognized = all(
                slot == gamma5
                or (isinstance(slot, tuple) and len(slot) == 3 and slot[0] in ("i", "v"))
                for slot in slots
            )
            if recognized and sum(slot != gamma5 for slot in slots) % 2:
                statistics["odd_words_skipped"] += 1
                return []
        statistics["words_forwarded"] += 1
        return original_trace_closed(slots)

    guarded.trace_guard_statistics = statistics
    return guarded


def make_trace_nog5_cache(original_trace_nog5, barred_state, maxsize: int = 2048):
    """Return an opt-in bounded exact cache of the ordinary Dirac trace.

    Example: make_trace_nog5_cache(dr.trace_nog5, lambda: dr.BARRED).
    Keys include the complete slot tuple and a frozen snapshot of BARRED.
    Each result is a new dictionary. Unknown inputs are passed to the original
    function; original exceptions propagate and are never cached. As with the
    underlying engine, callers must not mutate global BARRED concurrently
    during a trace. Independent diagram processes satisfy that requirement.
    """
    if not isinstance(maxsize, int) or isinstance(maxsize, bool) or maxsize < 1:
        raise ValueError("maxsize must be a positive integer")
    statistics = {"uncached_inputs_forwarded": 0}

    @lru_cache(maxsize=maxsize)
    def cached(slot_key, barred_key):
        # barred_key is part of the exact key even when the named index does
        # not occur in this word. The original reads the current engine state.
        result = original_trace_nog5(list(slot_key))
        return tuple(result.items())

    @wraps(original_trace_nog5)
    def traced(slots):
        if isinstance(slots, (tuple, list)) and all(
            isinstance(slot, tuple) and len(slot) == 3
            and slot[0] in ("i", "v") and isinstance(slot[1], str)
            and isinstance(slot[2], int) and slot[2] in (0, 1)
            for slot in slots
        ):
            try:
                slot_key, barred_key = tuple(slots), frozenset(barred_state())
                hash((slot_key, barred_key))
            except TypeError:
                pass
            else:
                return dict(cached(slot_key, barred_key))
        statistics["uncached_inputs_forwarded"] += 1
        return original_trace_nog5(slots)

    traced.cache_info = cached.cache_info
    traced.cache_clear = cached.cache_clear
    traced.trace_cache_statistics = statistics
    return traced
