"""
.. include:: ../README.md
"""
#from importlib.metadata import PackageNotFoundError, version
#
#try:
#    __version__ = version('goco_helpers')
#except:
#    __version__ = 'unknown'
#
#__all__ = ['__version__']
import warnings

warnings.warn(
    ("This package is deprecated and new versions will not be published "
     "here beyond version 0.4.1. Future versions will be available through"
     "'go-continuum' instead."),
    DeprecationWarning,
    stacklevel=2,
)
