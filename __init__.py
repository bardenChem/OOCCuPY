"""OOCCuPY checkout package for callers importing from its parent directory."""

if __package__:
    from .core import __version__
else:
    from core import __version__

__author__ = "Igor Barden Grillo"
__all__ = ["Wrapper"]


def __getattr__(name):
    if name == "Wrapper":
        from .pDynamoWrapper import Wrapper
        return Wrapper
    raise AttributeError(name)
