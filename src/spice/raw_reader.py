"""Binary raw-file reader for ngspice-39 (milestone M3a, sub-step 1.1.3).

ngspice-39 binary raw layout (verified on this container):

    Title: <text>\n
    Date: <text>\n
    Plotname: <text>\n
    Flags: real\n
    No. Variables: <nvars>\n
    No. Points: <npoints>\n
    Variables:\n
    \t<idx>\t<name>\t<type>\n      (one line per variable)
    Binary:\n
    <npoints x nvars little-endian IEEE-754 doubles, point-major>

The PySpice shared backend does NOT return current vectors for ngspice-39, so
currents are read from the raw file as i(<vsource>) (0-V ammeter), per the
known environment quirks.
"""
import re
from pathlib import Path

import numpy as np


class RawData:
    """Parsed ngspice binary raw file: .names, .time, .values (npoints, nvars)."""

    def __init__(self, names, time, values):
        self.names = list(names)          # lower-cased variable names
        self.time = time                  # np.ndarray [s]
        self.values = values              # np.ndarray (npoints, nvars)

    def vector(self, name):
        """Values of a variable by (case-insensitive) name."""
        key = name.strip().lower()
        for idx, nm in enumerate(self.names):
            if nm == key:
                return self.values[:, idx]
        raise KeyError(f"variable {name!r} not in raw file; have {self.names}")


def read_raw(path):
    """Parse an ngspice-39 binary raw file into a RawData object."""
    data = Path(path).read_bytes()
    marker = b"Binary:\n"
    idx = data.index(marker) + len(marker)
    header = data[:idx].decode("ascii", "replace")

    nvars = int(re.search(r"No\. Variables: (\d+)", header).group(1))
    npoints = int(re.search(r"No\. Points: (\d+)", header).group(1))
    names = [m.group(2).strip().lower()
             for m in re.finditer(r"^\t(\d+)\t(.+?)\t", header, re.M)]
    assert len(names) == nvars, "variable count mismatch in raw header"

    nbytes = npoints * nvars * 8
    assert len(data) >= idx + nbytes, "raw file truncated"
    values = np.frombuffer(data[idx:idx + nbytes], dtype="<f8")
    values = values.reshape(npoints, nvars).copy()
    return RawData(names, values[:, 0].copy(), values)
