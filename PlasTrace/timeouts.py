"""Optional native-stage wall-clock budgets; never a scheduler time limit."""
import time


TIMEOUT_OPTIONS = ("timeout", "qc_timeout", "assembly_timeout", "classify_timeout", "bin_timeout", "mash_timeout")


def validate_timeouts(args):
    for name in TIMEOUT_OPTIONS:
        value = getattr(args, name, None)
        if value is not None and (type(value) is not int or value < 0):
            raise ValueError(f"{name} must be a nonnegative integer (0 disables the limit)")


def stage_timeout(args, stage):
    validate_timeouts(args)
    name = "assembly" if stage == "assemble" else stage
    value = getattr(args, name + "_timeout", None)
    if value is None:
        value = getattr(args, "timeout", None)
    return value or None


class Deadline:
    """Share one budget across commands in one native stage, starting lazily.

    Preflight and final product validation are outside this budget. Time between
    native commands counts; separate samples/stages get separate instances.
    """
    def __init__(self, seconds):
        self.seconds = seconds or None
        self.started = None

    def remaining(self):
        if self.seconds is None:
            return None
        current = time.monotonic()
        if self.started is None:
            self.started = current
        return max(0, self.seconds - (current - self.started))
