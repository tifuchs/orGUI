"""Access XrayDB data that its public scattering-factor functions do not expose."""

import json

import numpy as np
import xraydb


def element_count():
    """Return the number of elements used to offset orGUI's special species."""
    db = xraydb.get_xraydb()
    if hasattr(db, "atomic_symbols"):
        return len(db.atomic_symbols)
    return len(db.get_cache("elements"))


def waasmaier_coefficients(ion):
    """Return the five scales, five exponents and offset for an exact ion name.

    The exponents use XrayDB's convention for sin(theta) / wavelength
    in inverse Angstrom.
    """
    db = xraydb.get_xraydb()
    table = db.tables["Waasmaier"]
    with db.engine.connect() as conn:
        row = conn.execute(table.select().where(table.c.ion == ion)).one()

    # XrayDB 4.6 selects its decoder based on the SQLite database format.
    unpack = getattr(db, "unpack", json.loads)
    return np.asarray(unpack(row.scale)), np.asarray(unpack(row.exponents)), row.offset
