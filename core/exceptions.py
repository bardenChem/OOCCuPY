"""Errors shared by the Python API and command line."""

class OOCCuPYError(Exception):
    exit_code = 1


class ConfigurationError(OOCCuPYError):
    exit_code = 2


class UnsupportedOperationError(ConfigurationError):
    """The requested operation has no implementation."""


class BackendUnavailableError(OOCCuPYError):
    exit_code = 3


class InputGenerationError(ConfigurationError):
    """An input could not be generated."""


class ExecutionError(OOCCuPYError):
    exit_code = 4

    def __init__(self, message, result=None):
        super().__init__(message)
        self.result = result


class ParsingError(OOCCuPYError):
    exit_code = 5


class ScientificValidationError(OOCCuPYError):
    exit_code = 6
