"""Run tree code that recurses once per tree level (Bio.Phylo, copy.deepcopy).

Large, ladder-like clade trees (e.g. AF1b, DR: depth > 200) exceed Python's
default recursion limit of 1000. Raising the limit alone risks overflowing the
C stack, so the function runs in a thread with a larger stack.
"""

import sys
import threading

RECURSION_LIMIT = 100000
STACK_SIZE = 512 * 1024 * 1024


def run_with_deep_recursion(func, *args, **kwargs):
    sys.setrecursionlimit(max(sys.getrecursionlimit(), RECURSION_LIMIT))
    threading.stack_size(STACK_SIZE)
    outcome = {}

    def target():
        try:
            outcome["value"] = func(*args, **kwargs)
        except BaseException as error:  # re-raised in the calling thread
            outcome["error"] = error

    thread = threading.Thread(target=target)
    thread.start()
    thread.join()

    if "error" in outcome:
        raise outcome["error"]
    return outcome.get("value")
