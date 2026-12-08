"""Error type for problems in the input data. The command line prints the
message and exits with code 2, without a Python traceback."""


class InputError(Exception):
    """Bad or inconsistent input: the run must stop."""
