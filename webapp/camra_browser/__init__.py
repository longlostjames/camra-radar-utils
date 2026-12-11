"""Web browser for processed CAMRa radar campaign data."""

__version__ = "1.0.0"

__all__ = ["create_app"]


def create_app(*args, **kwargs):
    """Lazy re-export so importing the package does not pull in matplotlib."""
    from .app import create_app as _create_app

    return _create_app(*args, **kwargs)
