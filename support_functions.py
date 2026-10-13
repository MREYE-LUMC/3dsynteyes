from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import stats

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import NDArray


def conditional_sgm(
    mu: NDArray, cov: NDArray, known_indices: list[int], known_values: NDArray | float
) -> tuple[NDArray, NDArray]:
    """Compute the conditional Gaussian distribution.

    Parameters
    ----------
    mu : np.ndarray
        Mean vector of the full Gaussian.
    cov : np.ndarray
        Covariance matrix of the full Gaussian.
    known_indices : list[int]
        Indices of variables conditioned on.
    known_values : np.ndarray | float
        Observed values for the variables in ``known_indices``.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Conditional mean vector and conditional covariance matrix.
    """
    unknown_indices = [i for i in range(len(mu)) if i not in set(known_indices)]

    mu_known = mu[known_indices]
    mu_unknown = mu[unknown_indices]

    cov_known_known = cov[np.ix_(known_indices, known_indices)]
    cov_known_unknown = cov[np.ix_(known_indices, unknown_indices)]
    cov_unknown_known = cov[np.ix_(unknown_indices, known_indices)]
    cov_unknown_unknown = cov[np.ix_(unknown_indices, unknown_indices)]

    cov_known_known_inv = np.linalg.inv(cov_known_known)

    conditional_mean = mu_unknown + cov_unknown_known @ cov_known_known_inv @ (known_values - mu_known)
    conditional_cov = cov_unknown_unknown - cov_unknown_known @ cov_known_known_inv @ cov_known_unknown

    return conditional_mean, conditional_cov


def zernike_index(order: int) -> NDArray:
    """Create Zernike polynomial (n, m) index pairs.

    Parameters
    ----------
    order : int
        Maximum radial Zernike order.

    Returns
    -------
    np.ndarray
        Array of shape ``(k, 2)`` containing ``(n, m)`` pairs.
    """
    idx = np.array([])
    for n in range(order + 1):
        for m in range(-1 * n, n + 1, 2):
            idx = np.append(idx, [n, m])

    return np.reshape(idx, (int(len(idx) / 2), 2))


def convert_to_single_orig_synteyes(
    eigencornea: NDArray, conv_ec: NDArray, avg_ec: NDArray, lens_za: NDArray
) -> pd.DataFrame:
    """Convert one eigencornea sample to SyntEyes format.

    Parameters
    ----------
    eigencornea : np.ndarray
        One eigencornea sample of 18 biometric latent variables.
    conv_ec : np.ndarray
        Conversion matrix from eigencornea coefficients to corneal surface Zernikes and pachymetry.
    avg_ec : np.ndarray
        Mean corneal Zernikes and pachymetry added after conversion (eigencorneas have zero mean).
    lens_za : np.ndarray
        Anterior lens Zernike coefficients (mm, 5th order, 5.5 mm diameter).

    Returns
    -------
    pandas.DataFrame
        Single-row dataframe with SyntEyes fields.
    """
    zerniken = 0.001 * eigencornea[6:18].reshape(1, -1) @ conv_ec.T
    zerniken += avg_ec

    synteyes_array = np.append(eigencornea[:6], zerniken)

    synteyes = {"CCT": synteyes_array[96]}
    synteyes["ACD"] = synteyes_array[0]
    synteyes["LT"] = synteyes_array[1]
    synteyes["AL"] = synteyes_array[2]
    synteyes["VD"] = synteyes_array[2] - synteyes_array[0] - synteyes_array[1] - synteyes_array[96] - 0.2
    synteyes["RT"] = 0.2
    synteyes["Rla"] = synteyes_array[3]
    synteyes["Rlp"] = synteyes_array[4]
    synteyes["Qla"] = -3.1316
    synteyes["Qlp"] = -1
    synteyes["Pupil"] = 5
    synteyes["nc"] = 1.376
    synteyes["na"] = 1.336
    synteyes["nv"] = 1.336
    num5 = synteyes_array[5]
    synteyes["nl"] = (
        1000
        * (synteyes["nv"] * (synteyes["LT"] - synteyes["Rla"]) + synteyes["na"] * (synteyes["LT"] + synteyes["Rlp"]))
        + num5 * synteyes["Rla"] * synteyes["Rlp"]
        - np.sqrt(
            -4
            * 10**6
            * synteyes["na"]
            * synteyes["nv"]
            * synteyes["LT"]
            * (synteyes["LT"] - synteyes["Rla"] + synteyes["Rlp"])
            + (
                1000 * synteyes["nv"] * (-1 * synteyes["LT"] + synteyes["Rla"])
                + 1000 * synteyes["na"] * (-1 * synteyes["LT"] - 1 * synteyes["Rlp"])
                - num5 * synteyes["Rla"] * synteyes["Rlp"]
            )
            ** 2
        )
    ) / (2000 * (synteyes["LT"] - synteyes["Rla"] + synteyes["Rlp"]))

    ind_lens = zernike_index(6)
    lens_za_array = np.tile(lens_za, (1, 1))
    for idx in range(lens_za_array.shape[1]):
        lens_n = int(ind_lens[idx, 0])
        lens_m = int(ind_lens[idx, 1])
        synteyes[f"LensAntZ({lens_n},{lens_m})"] = [lens_za_array[:, idx][0]]
    ind_cor = zernike_index(8)
    cor_za = synteyes_array[6:51].reshape(1, -1)
    for idx in range(cor_za.shape[1]):
        cor_n = int(ind_cor[idx, 0])
        cor_m = int(ind_cor[idx, 1])
        synteyes[f"CorAntZ({cor_n},{cor_m})"] = [cor_za[:, idx][0]]
    cor_zp = synteyes_array[51:96].reshape(1, -1)
    for idx in range(cor_zp.shape[1]):
        cor_n = int(ind_cor[idx, 0])
        cor_m = int(ind_cor[idx, 1])
        synteyes[f"CorPostZ({cor_n},{cor_m})"] = [cor_zp[:, idx][0]]

    return pd.DataFrame.from_dict(synteyes)


def create_retina_curvature(synteyes_orig: pd.DataFrame, mu_retina: NDArray, cov_retina: NDArray) -> pd.DataFrame:
    """Add retinal curvature values conditioned on axial length.

    Parameters
    ----------
    synteyes_orig : pandas.DataFrame
        Generated SyntEyes dataframe without retinal curvature columns.
    mu_retina : np.ndarray
        Mean vector for the retina model (mm).
    cov_retina : np.ndarray
        Covariance matrix for the retina model (mm).

    Returns
    -------
    pandas.DataFrame
        Copy of the input dataframe with ``RetNT``, ``RetIS``, and ``RetPA`` added.
    """
    synteyes = synteyes_orig.copy()

    # The SyntEyes axial length includes the retinal thickness, the retina model's axial length does not
    axial_lengths = np.array(synteyes["AL"] - synteyes["RT"])

    n_rows = len(axial_lengths)
    cond_sgm = np.empty((n_rows, 3))
    for idx, al in enumerate(axial_lengths):
        conditional_mean_sgm, conditional_cov_sgm = conditional_sgm(mu_retina, cov_retina, [0], al)
        cond_sgm[idx, :] = stats.multivariate_normal.rvs(mean=conditional_mean_sgm, cov=conditional_cov_sgm)

    synteyes["RetNT"] = cond_sgm[:, 0]
    synteyes["RetIS"] = cond_sgm[:, 1]
    synteyes["RetPA"] = cond_sgm[:, 2]
    return synteyes


def create_mgmm_data(
    mu: Sequence[NDArray] | NDArray,
    cov: Sequence[NDArray] | NDArray,
    weights: Sequence[float] | NDArray[np.floating],
    n: int,
    rng: np.random.Generator | None = None,
) -> NDArray:
    """Sample from a weighted Gaussian mixture model.

    Parameters
    ----------
    mu : Sequence[np.ndarray]
        Mean vectors for each component.
    cov : Sequence[np.ndarray]
        Covariance matrices for each component.
    weights : Sequence[float]
        Mixture weights for each component.
    n : int
        Number of samples to generate.
    rng : np.random.Generator
        Random number generator used to decide the mixture components for each sample.

    Returns
    -------
    np.ndarray
        Generated samples in latent eigencornea space.

    Raises
    ------
    ValueError
        If the lengths of ``mu``, ``cov``, and ``weights`` do not match.
    """
    if not len(mu) == len(cov) == len(weights):
        raise ValueError("mu, cov, and weights must have the same length")

    if rng is None:
        rng = np.random.default_rng()

    counts = rng.multinomial(n, weights)
    samples = [
        rng.multivariate_normal(mean, covariance, size=count)
        for mean, covariance, count in zip(mu, cov, counts, strict=True)
    ]

    return np.vstack(samples)
