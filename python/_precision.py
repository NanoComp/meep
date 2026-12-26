"""The precision of the fields, chosen when meep is imported.

Meep configured with --with-precision=both has its compiled modules in both precisions: _meep and
meep.mpb._mpb in double precision, and _meep_single and meep.mpb._mpb_single in single
precision.  The environment variable MEEP_PRECISION=single makes `import meep` use the
single-precision modules, and MEEP_PRECISION=double (or no MEEP_PRECISION) the double-precision
ones.  Meep built in one precision has only _meep and _mpb, and MEEP_PRECISION, if set, must
name that precision.
"""

import importlib
import importlib.util
import os
import sys

PRECISION = os.environ.get("MEEP_PRECISION", "").strip().lower()
if PRECISION not in ("", "double", "single"):
    raise ImportError(
        f"MEEP_PRECISION={os.environ['MEEP_PRECISION']!r}: use double or single"
    )


def use_modules(package, module):
    """Make package.module (meep._meep or meep.mpb._mpb), which the SWIG wrapper of the package
    imports next, the compiled module of the precision MEEP_PRECISION asks for."""
    if importlib.util.find_spec(f"{package}.{module}_single") is not None:
        if PRECISION == "single":
            single = importlib.import_module(f"{package}.{module}_single")
            sys.modules[f"{package}.{module}"] = single
    elif PRECISION and module == "_meep":  # Meep built in one precision
        built = importlib.import_module(f"{package}.{module}")
        precision = "single" if built.is_single_precision() else "double"
        if precision != PRECISION:
            raise ImportError(
                f"MEEP_PRECISION={PRECISION}, but this Meep is built in {precision} "
                "precision only (configure --with-precision=both builds both precisions)"
            )
