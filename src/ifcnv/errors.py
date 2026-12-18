"""Exceptions raised by ifCNV."""


class InputError(ValueError):
    """An input file or a parameter cannot be used as given.

    The command-line interface reports these errors as one message, without a
    traceback: they call for a change of input, not for a bug report.
    """
