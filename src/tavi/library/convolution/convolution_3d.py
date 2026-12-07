"""3D convolution."""

import functools
import warnings
from enum import StrEnum
from typing import NamedTuple

import numpy as np

from tavi.library.experiment.utilities import proj_with_constraint, quadric_proj


class SimModel(StrEnum):
    """Simulation packages that can supply a dispersion model."""

    Sunny = "Sun(n)y"
    Phonopy = "Phonopy"


# ------------- temporary code to fake a model----------------------
# Will be replaced with adapter to Sunny initially then phononpy later.


def model_disp(vq1: np.ndarray, vq2: np.ndarray, vq3: np.ndarray, sj: float) -> np.ndarray:
    """Return two-band energies (num_bands, ...) at the given Q points for a fake 3D ferromagnet."""
    # gamma_q = np.cos(2 * np.pi * vq1)
    gamma_q = (np.cos(2 * np.pi * vq1) + np.cos(2 * np.pi * vq2) + np.cos(2 * np.pi * vq3)) / 3

    disp = 2 * sj * (1 - gamma_q)
    disp = np.array((disp - 2, disp + 2))

    # reshape if only one band
    # num_disp = len(disp.shape)
    # if num_disp == 1:
    #     disp = np.reshape(disp, (1, np.size(disp)))
    return disp


def model_inten(vq1: np.ndarray, vq2: np.ndarray, vq3: np.ndarray) -> np.ndarray:
    """Return two-band intensities (num_bands, ...) at the given Q points, S/2 everywhere."""
    inten = np.ones_like(vq1, dtype=float) / 2
    inten = np.array((inten, inten))

    # reshape if only one band
    # num_inten = len(inten.shape)
    # if num_inten == 1:
    #     inten = np.reshape(inten, (1, np.size(inten)))

    return inten


# ----------------------------------------------------------------


# -------------------------------------------------------
# fake resolution matrix and resolution ellipses
# -------------------------------------------------------
def rotation_matrix_4d(theta_deg: float) -> np.ndarray:
    """Return a 4D rotation by theta_deg in the (Q1, E) plane."""
    theta = np.radians(theta_deg)
    c = np.cos(theta)
    s = np.sin(theta)
    return np.array(
        [
            [c, 0, 0, -s],
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [s, 0, 0, c],
        ]
    )


def resolution_matrix(hkl: tuple[float, float, float], en: float) -> tuple[float, np.ndarray]:
    """
    Return a fake (r0, rez_mat) for a single scan point (h, k, l, en).

    r0 is a constant prefactor; rez_mat is a symmetric positive-definite 4x4 matrix in (Q1, Q2, Q3, E).
    """
    sigma1, sigma2 = 0.3, 0.02
    sigma3 = sigma4 = 0.2
    angle = -80
    mat = np.diag([1 / sigma1**2, 1 / sigma3**2, 1 / sigma4**2, 1 / sigma2**2])

    rot = rotation_matrix_4d(angle)
    rez_mat = rot.T @ mat @ rot
    r0 = 1

    return r0, rez_mat


def incoh_sigma_en(mat: np.ndarray) -> float:
    """Return the incoherent energy width of a 4D resolution matrix."""
    elem = quadric_proj(quadric_proj(quadric_proj(mat, 2), 1), 0)[0, 0]

    return 1 / np.sqrt(np.abs(elem))


def incoh_sigma_qs(mat: np.ndarray) -> tuple[float, float, float]:
    """Return the incoherent widths along q1, q2 and q3 of a 3D matrix."""
    mat_2 = quadric_proj(mat, 2)
    elem1 = abs(quadric_proj(mat_2, 1)[0, 0])
    elem2 = abs(quadric_proj(mat_2, 0)[0, 0])
    elem3 = abs(quadric_proj(quadric_proj(mat, 1), 0)[0, 0])

    return (1 / np.sqrt(elem1), 1 / np.sqrt(elem2), 1 / np.sqrt(elem3))


def coh_sigma(mat: np.ndarray, axis: int) -> float:
    """Return the coherent width of mat along axis."""
    idx = int(axis)

    return 1 / np.sqrt(np.abs(mat[idx, idx]))


@functools.cache
def generate_meshgrid(num_of_sigmas: float = 3, num_pts: tuple[int, int, int] = (10, 10, 10)) -> list[np.ndarray]:
    """Return a unit (Q1, Q2, Q3) meshgrid spanning +/- num_of_sigmas with num_pts intervals per axis."""
    pts_qh, pts_qk, pts_ql = num_pts
    qh = np.linspace(-num_of_sigmas, num_of_sigmas, pts_qh + 1)
    qk = np.linspace(-num_of_sigmas, num_of_sigmas, pts_qk + 1)
    ql = np.linspace(-num_of_sigmas, num_of_sigmas, pts_ql + 1)
    return np.meshgrid(qh, qk, ql, indexing="ij")  # shape (3, N1, N2, N3)


def generate_pts(
    mat_hkl: np.ndarray,
    num_of_sigmas: float = 3,
    num_pts: tuple[int, int, int] = (10, 10, 10),
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return Q offsets (3, N) inside the num_of_sigmas ellipsoid of mat_hkl, the grid mask and the cell volume."""
    # Sample along the principal axes, not Q1/Q2/Q3: a steep dispersion makes the constrained ellipsoid
    # thin and tilted, and an axis-aligned grid would then land only a handful of points inside it.
    evals, evecs = np.linalg.eigh(mat_hkl)
    vu = np.array(generate_meshgrid(num_of_sigmas, num_pts))  # (3, N1, N2, N3), in units of sigma
    idx = np.sum(vu**2, axis=0) < num_of_sigmas**2
    vq = (evecs / np.sqrt(evals)) @ vu[:, idx]
    elem_vol = float(np.prod(2 * num_of_sigmas / np.asarray(num_pts)) / np.sqrt(np.prod(evals)))
    return vq, idx, elem_vol


"""
Most common use of convolution with Sunny or SpinW calculation is a 3D convolution then projection onto 1D or 2D.

Take Sunny as example, after constructing exchange Hamiltonian, it returns two matrices, the energy levels of each band,
intensity of each band, and the hkl in the same index of energy and intensity. To compare simulation with TAS measurements,
we need to do a 3D convolution of model with resolution and project onto 2D or 1D. This class handles this use case.

It assumes the dispersion dE can be approximated linearly within resolution ellipsoid.
"""


def constraint(h: float, k: float, l: float, dq: float = 1e-4, sj: float = 5) -> np.ndarray:
    """Return dE/d(h, k, l) for each band at (h, k, l) by central differences, shape (num_bands, 3)."""
    q0 = np.array([h, k, l], dtype=float)
    steps = dq * np.eye(3)  # one step per direction
    e_plus = np.stack([model_disp(*(q0 + d), sj=sj) for d in steps], axis=-1)
    e_minus = np.stack([model_disp(*(q0 - d), sj=sj) for d in steps], axis=-1)
    return (e_plus - e_minus) / (2 * dq)


def get_max_step(arr: np.ndarray, axis: int) -> float:
    """Return the largest mean step of arr along axis, ignoring NaN; zero if all NaN."""
    # Rows outside the ellipsoid mask are all-NaN, which makes nanmean warn; those rows are expected.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        steps = np.nanmean(np.abs(np.diff(arr, axis=axis)), axis=axis)
    if np.isnan(steps).all():
        return 0.0
    return float(np.nanmax(steps))


class ConvolutionResult(NamedTuple):
    """Per-band results of the 3D convolution at a single hkl, each indexed by band."""

    energies: np.ndarray  # (num_bands,) band energy at hkl
    intensities: np.ndarray  # (num_bands,) resolution-convolved intensity at (hkl, E_n)
    r0s: np.ndarray  # (num_bands,)
    mat_hkls: np.ndarray  # (num_bands, 3, 3) resolution matrix reduced onto the dispersion surface
    sigma_qs: np.ndarray  # (num_bands, 3) incoherent Q widths of mat_hkl
    sigma_en_incohs: np.ndarray  # (num_bands,)
    sigma_en_cohs: np.ndarray  # (num_bands,)
    en_windows: np.ndarray  # (num_bands, 2) E_n -/+ num_of_sigmas * sigma_en_incoh
    num_pts: np.ndarray  # (num_bands, 3) grid intervals used along the principal axes of mat_hkl


def convolution(
    hkl: tuple[float, float, float],
    sj: float = 5,
    dq: float = 1e-4,
    num_of_sigmas: float = 3,
    pt: int = 10,
    max_pt: int = 100,
    energy_rez_factor: float = 1 / 5,
) -> ConvolutionResult:
    """
    Return per-band energies, intensities, constrained hkl matrices and resolution widths at hkl.

    For each band n, the resolution matrix is evaluated at (hkl, E_n) and E is eliminated with the
    linearised dispersion E = b_n . Q (Robinson, Eq. 16-18). The reduced 3x3 matrix only sets the Q
    region to sample; the weights use the full 4D matrix with the exact dispersion, so curvature
    within the ellipsoid is still captured.
    """
    e_idx = 3  # resolution matrix is ordered (Q1, Q2, Q3, E)
    h, k, l = hkl
    ens = model_disp(h, k, l, sj=sj)  # (num_bands,)
    bs = constraint(h, k, l, dq=dq, sj=sj)  # (num_bands, 3)

    r0s, mat_hkls, sigma_qs, sigma_en_incohs, sigma_en_cohs, en_windows = [], [], [], [], [], []
    intensities, num_pts = [], []
    for n, (en, b) in enumerate(zip(ens, bs)):
        r0, res_mat = resolution_matrix(hkl, en)
        mat_hkl = proj_with_constraint(res_mat, b, e_idx)
        sigma_q = incoh_sigma_qs(mat_hkl)
        sigma_en_incoh = incoh_sigma_en(res_mat)
        sigma_en_coh = coh_sigma(res_mat, e_idx)

        r0s.append(r0)
        mat_hkls.append(mat_hkl)
        sigma_qs.append(sigma_q)
        sigma_en_incohs.append(sigma_en_incoh)
        sigma_en_cohs.append(sigma_en_coh)
        en_windows.append((en - num_of_sigmas * sigma_en_incoh, en + num_of_sigmas * sigma_en_incoh))
        # No "dispersion outside the energy window" skip as in the old code: the ellipsoid is centred
        # on (hkl, E_n), so band n always passes through it.

        # Coarse grid first. The linear part b . Q is already exact on the principal-axis grid, so
        # refine an axis only where the dispersion's curvature (E - E_n - b . Q) steps more than en_rez.
        pts = [pt, pt, pt]
        vq, idx, _ = generate_pts(mat_hkl, num_of_sigmas, tuple(pts))
        residual = np.full(idx.shape, np.nan)
        residual[idx] = model_disp(vq[0] + h, vq[1] + k, vq[2] + l, sj=sj)[n] - en - b @ vq
        en_rez = sigma_en_coh * energy_rez_factor
        for i in range(3):
            step = get_max_step(residual, axis=i)
            if step > en_rez:
                # Capped because a strongly curved dispersion would otherwise blow up the grid size.
                pts[i] = int(min(np.ceil(pts[i] * step / en_rez), max_pt))

        vq, _, elem_vol = generate_pts(mat_hkl, num_of_sigmas, tuple(pts))
        disp_n = model_disp(vq[0] + h, vq[1] + k, vq[2] + l, sj=sj)[n]  # (N,), band n only
        vqe = np.vstack((vq, disp_n - en))  # (4, N)
        weights = np.einsum("ip,ij,jp->p", vqe, res_mat, vqe)  # x^T M x per point

        # exp(-125 / 2) is negligible; the cut only spares model_inten the far-off points.
        keep = weights < 5**3
        vq_keep = vq[:, keep]
        inten_n = model_inten(vq_keep[0] + h, vq_keep[1] + k, vq_keep[2] + l)[n]

        # sqrt(det M) / (2 pi)^2 normalises the 4D Gaussian resolution function to unit volume.
        norm = np.sqrt(np.linalg.det(res_mat)) / (2 * np.pi) ** 2
        intensities.append(r0 * norm * elem_vol * np.sum(inten_n * np.exp(-weights[keep] / 2)))
        num_pts.append(pts)

    return ConvolutionResult(
        energies=np.asarray(ens),
        intensities=np.asarray(intensities),
        r0s=np.asarray(r0s),
        mat_hkls=np.asarray(mat_hkls),
        sigma_qs=np.asarray(sigma_qs),
        sigma_en_incohs=np.asarray(sigma_en_incohs),
        sigma_en_cohs=np.asarray(sigma_en_cohs),
        en_windows=np.asarray(en_windows),
        num_pts=np.asarray(num_pts),
    )
