"""Phonon and thermal-conductivity (kappa) benchmark: kappa JSON I/O and the
imaginary-mode check used by the kappa pipeline, metrics and eval scripts.
"""

import numpy as np
import pandas as pd

from matbench_discovery.enums import Key
from matbench_discovery.phonons.schema import normalize_kappa_result


def read_kappa_json(path: str) -> pd.DataFrame:
    """Read a kappa prediction/reference JSON file indexed by material_id.

    Requires canonical field names and unique, non-empty material IDs.
    """
    rows = pd.read_json(path).to_dict(orient="records")
    df_kappa = pd.DataFrame([normalize_kappa_result(row) for row in rows])
    df_kappa = df_kappa.set_index(str(Key.mat_id))
    if not df_kappa.index.is_unique:
        duplicates = sorted(set(df_kappa.index[df_kappa.index.duplicated()]))
        raise ValueError(f"{path} has duplicate material IDs {duplicates}")
    return df_kappa


# acoustic modes at gamma come out slightly negative from numerical noise (measured
# ~-5e-8 THz on stable fcc Cu), so only frequencies below this count as imaginary
IMAGINARY_FREQ_THRESHOLD = -0.01


def check_imaginary_freqs(frequencies: np.ndarray) -> bool:
    """Whether (n_qpoints, n_bands) frequencies with Gamma first are all NaN or have
    imaginary modes (acoustic Gamma modes only below IMAGINARY_FREQ_THRESHOLD).
    """
    # Unstable optical modes can sort below the three acoustic translations.
    gamma = frequencies[0]
    by_magnitude = gamma[np.argsort(np.abs(gamma))]
    return bool(
        np.all(pd.isna(frequencies))
        or np.any(by_magnitude[3:] < 0)
        or np.any(by_magnitude[:3] < IMAGINARY_FREQ_THRESHOLD)
        or np.any(frequencies[1:] < 0)
    )
