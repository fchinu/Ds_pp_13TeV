import os
# Use only one thread per worker
for _threads_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_threads_var, "1")

from pathlib import Path
from functools import partial
import multiprocessing as mp
import ROOT
import numpy as np
import scipy.linalg
import matplotlib.pyplot as plt
from scipy.stats import norm, spearmanr
from tqdm import tqdm


ROOT.TH1.AddDirectory(False)

infiles = {
    "pp": Path(__file__).parent.parent / "Ratios" / "ds_over_dp_ratio_ptint_pp.root",
    "pbpb": Path(__file__).parent.parent / "Ratios" / "ds_over_dp_ratio_ptint_pbpb.root",
    "oo": Path(__file__).parent.parent / "Ratios" / "ds_over_dp_ratio_ptint_oo.root",
}

# systematic sources, from the name used for the rho's to the suffix of the graphs in the files
syst_sources = {
    "rawyield": "rawyield",
    "np_frac": "np_frac",
    "bdt_eff": "bdt_eff",
    "pt_shape": "pt_shape",
    "extrapolation": "extrap",
}
# rhos = {
#     "rawyield": {
#         "pp": 0.3,
#         "pbpb": 0.3,
#         "pp_pbpb": 0.2,
#     },
#     "np_frac": {
#         "pp": 0.8,
#         "pbpb": 0.8,
#         "pp_pbpb": 0.5,
#     },
#     "bdt_eff": {
#         "pp": 0.8,
#         "pbpb": 0.8,
#         "pp_pbpb": 0.7,
#     },
#     "pt_shape": {
#         "pp": 0.8,
#         "pbpb": 0.8,
#         "pp_pbpb": 0.,
#     },
#     "extrapolation": {
#         "pp": 0.6,
#         "pbpb": 0.6,
#         "pp_pbpb": 0.3,
#     },
# }



# rhos = {
#     "rawyield": {
#         "pp": 0.3,
#         "pbpb": 0.3,
#         "oo": 0.3,
#         "pp_pbpb": 0.2,
#         "pp_pbpb_oo": 0.2,
#     },
#     "np_frac": {
#         "pp": 1.,
#         "pbpb": 1.,
#         "oo": 1.,
#         "pp_pbpb": 1.,
#         "pp_pbpb_oo": 1.,
#     },
#     "bdt_eff": {
#         "pp": 1.0,
#         "pbpb": 1.0,
#         "oo": 1.0,
#         "pp_pbpb": 0.4,
#         "pp_pbpb_oo": 0.4,
#     },
#     "pt_shape": {
#         "pp": 1.0,
#         "pbpb": 1.0,
#         "oo": 1.0,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
#     "extrapolation": {
#         "pp": 1.,
#         "pbpb": 1.,
#         "oo": 1.,
#         "pp_pbpb": 0.3,
#         "pp_pbpb_oo": 0.3,
#     },
# }

rhos = {
    "rawyield": {
        "pp": 0.3,
        "pbpb": 0.3,
        "oo": 0.3,
        "pp_pbpb": 0.2,
        "pp_pbpb_oo": 0.2,
    },
    "np_frac": {
        "pp": 0.8,
        "pbpb": 0.8,
        "oo": 0.8,
        "pp_pbpb": 0.8,
        "pp_pbpb_oo": 0.8,
    },
    "bdt_eff": {
        "pp": 0.8,
        "pbpb": 0.8,
        "oo": 0.8,
        "pp_pbpb": 0.4,
        "pp_pbpb_oo": 0.4,
    },
    "pt_shape": {
        "pp": 0.8,
        "pbpb": 0.8,
        "oo": 0.8,
        "pp_pbpb": 0.,
        "pp_pbpb_oo": 0.,
    },
    "extrapolation": {
        "pp": 0.6,
        "pbpb": 0.6,
        "oo": 0.6,
        "pp_pbpb": 0.3,
        "pp_pbpb_oo": 0.3,
    },
}

# rhos = {
#     "rawyield": {
#         "pp": 0.,
#         "pbpb": 0.,
#         "oo": 0.,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
#     "np_frac": {
#         "pp": 0.,
#         "pbpb": 0.,
#         "oo": 0.,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
#     "bdt_eff": {
#         "pp": 0.,
#         "pbpb": 0.,
#         "oo": 0.,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
#     "pt_shape": {
#         "pp": 0.,
#         "pbpb": 0.,
#         "oo": 0.,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
#     "extrapolation": {
#         "pp": 0.,
#         "pbpb": 0.,
#         "oo": 0.,
#         "pp_pbpb": 0.,
#         "pp_pbpb_oo": 0.,
#     },
# }

# rhos = {
#     "rawyield": {
#         "pp": 0,
#         "pbpb": 0,
#         "pp_pbpb": 0,
#     },
#     "np_frac": {
#         "pp": 0,
#         "pbpb": 0,
#         "pp_pbpb": 0
#     },
#     "bdt_eff": {
#         "pp": 0,
#         "pbpb": 0,
#         "pp_pbpb": 0,
#     },
#     "pt_shape": {
#         "pp": 0,
#         "pbpb": 0,
#         "pp_pbpb": 0
#     },
#     "extrapolation": {
#         "pp": 0,
#         "pbpb": 0,
#         "pp_pbpb": 0,
#     },
# }

rhos_confidence_intervals = {
    "rawyield": {
        "pp": [0., 0.5],
        "pbpb": [0., 0.5],
        "pp_pbpb": [0.1, 0.4],
    },
    "np_frac": {
        "pp": [0.6, 1.0],
        "pbpb": [0.6, 1.0],
        "pp_pbpb": [0., 1.0],
    },
    "bdt_eff": {
        "pp": [0.6, 1.0],
        "pbpb": [0.6, 1.0],
        "pp_pbpb": [0.4, 1.0],
    },
    "pt_shape": {
        "pp": [0.6, 1.0],
        "pbpb": [0.6, 1.0],
        "pp_pbpb": [0., 1.0],
    },
    "extrapolation": {
        "pp": [0.4, 1.0],
        "pbpb": [0.4, 1.0],
        "pp_pbpb": [0.1, 1.0],
    },
}

def get_data(system):
    """
    Get the ratio, its uncertainties and the systematic uncertainty of each source from the
    ROOT file of a given collision system.

    Args:
        system (str): The collision system, one of the keys of infiles.

    Returns:
        tuple: x values, y values, statistical uncertainties, a dict with the systematic
            uncertainty of each source and the total systematic uncertainty (without BR).
    """
    with ROOT.TFile.Open(str(infiles[system].resolve())) as f:
        g_stat = f.Get("gstat_ds_over_dp_ptint")
        g_syst_tot = f.Get("gsyst_tot_nobr_ds_over_dp_ptint")
        g_syst = {}
        for syst_name, suffix in syst_sources.items():
            g_syst[syst_name] = f.Get(f"gsyst_{suffix}_ds_over_dp_ptint")
            if not g_syst[syst_name]:
                raise ValueError(f"Graph gsyst_{suffix}_ds_over_dp_ptint not found in "
                                 f"{infiles[system]}")

        x, y, stat, syst_tot = [], [], [], []
        syst = {syst_name: [] for syst_name in syst_sources}
        for i in range(g_stat.GetN()):
            x.append(g_stat.GetPointX(i))
            y.append(g_stat.GetPointY(i))
            stat.append(g_stat.GetErrorY(i))
            syst_tot.append(g_syst_tot.GetErrorY(i))
            for syst_name, g in g_syst.items():
                syst[syst_name].append(g.GetErrorY(i))

    return x, y, stat, syst, syst_tot

def build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos):
    cov_pp = np.zeros((len(stat_pp), len(stat_pp)))
    # add the statistical and systematic uncertainty as a fully uncorrelated component
    for i in range(len(stat_pp)):
        cov_pp[i][i] = stat_pp[i]**2
        for syst_name in syst_pp.keys():
            cov_pp[i][i] += syst_pp[syst_name][i]**2
    # add the systematic uncertainty as a fully correlated component
    for i in range(len(stat_pp)):
        for j in range(len(stat_pp)):
            if i != j:
                for syst_name, rho_pp in rhos.items():
                    cov_pp[i][j] += rho_pp["pp"] * syst_pp[syst_name][i] * syst_pp[syst_name][j]

    cov_pbpb = np.zeros((len(stat_pbpb), len(stat_pbpb)))
    # add the statistical and systematic uncertainty as a fully uncorrelated component
    for i in range(len(stat_pbpb)):
        cov_pbpb[i][i] = stat_pbpb[i]**2
        for syst_name in syst_pbpb.keys():
            cov_pbpb[i][i] += syst_pbpb[syst_name][i]**2
    # add the systematic uncertainty as a fully correlated component
    for i in range(len(stat_pbpb)):
        for j in range(len(stat_pbpb)):
            if i != j:
                for syst_name, rho_pbpb in rhos.items():
                    cov_pbpb[i][j] += rho_pbpb["pbpb"] * syst_pbpb[syst_name][i] * syst_pbpb[syst_name][j]

    cov_total = np.zeros((len(stat_pp) + len(stat_pbpb), len(stat_pp) + len(stat_pbpb)))
    cov_total[:len(stat_pp), :len(stat_pp)] = cov_pp
    cov_total[len(stat_pp):, len(stat_pp):] = cov_pbpb

    # add the correlation between pp and PbPb
    for i in range(len(stat_pp)):
        for j in range(len(stat_pbpb)):
            for syst_name, rho_pp_pbpb in rhos.items():
                cov_total[i][len(stat_pp) + j] += rho_pp_pbpb["pp_pbpb"] * syst_pp[syst_name][i] * syst_pbpb[syst_name][j]
            cov_total[len(stat_pp) + j][i] = cov_total[i][len(stat_pp) + j] # symmetric matrix

    return cov_total

def build_covariance_matrix_with_oo(stat_pp, syst_pp, stat_pbpb, syst_pbpb, stat_oo, syst_oo, rhos):
    cov_pp = np.zeros((len(stat_pp), len(stat_pp)))
    # add the statistical and systematic uncertainty as a fully uncorrelated component
    for i in range(len(stat_pp)):
        cov_pp[i][i] = stat_pp[i]**2
        for syst_name in syst_pp.keys():
            cov_pp[i][i] += syst_pp[syst_name][i]**2
    # add the systematic uncertainty as a fully correlated component
    for i in range(len(stat_pp)):
        for j in range(len(stat_pp)):
            if i != j:
                for syst_name, rho_pp in rhos.items():
                    cov_pp[i][j] += rho_pp["pp"] * syst_pp[syst_name][i] * syst_pp[syst_name][j]

    cov_pbpb = np.zeros((len(stat_pbpb), len(stat_pbpb)))
    # add the statistical and systematic uncertainty as a fully uncorrelated component
    for i in range(len(stat_pbpb)):
        cov_pbpb[i][i] = stat_pbpb[i]**2
        for syst_name in syst_pbpb.keys():
            cov_pbpb[i][i] += syst_pbpb[syst_name][i]**2
    # add the systematic uncertainty as a fully correlated component
    for i in range(len(stat_pbpb)):
        for j in range(len(stat_pbpb)):
            if i != j:
                for syst_name, rho_pbpb in rhos.items():
                    cov_pbpb[i][j] += rho_pbpb["pbpb"] * syst_pbpb[syst_name][i] * syst_pbpb[syst_name][j]

    cov_oo = np.zeros((len(stat_oo), len(stat_oo)))
    # add the statistical and systematic uncertainty as a fully uncorrelated component
    for i in range(len(stat_oo)):
        cov_oo[i][i] = stat_oo[i]**2
        for syst_name in syst_oo.keys():
            cov_oo[i][i] += syst_oo[syst_name][i]**2
    # add the systematic uncertainty as a fully correlated component
    for i in range(len(stat_oo)):
        for j in range(len(stat_oo)):
            if i != j:
                for syst_name, rho_oo in rhos.items():
                    cov_oo[i][j] += rho_oo["oo"] * syst_oo[syst_name][i] * syst_oo[syst_name][j]

    cov_total = np.zeros((len(stat_pp) + len(stat_pbpb) + len(stat_oo), len(stat_pp) + len(stat_pbpb) + len(stat_oo)))
    cov_total[:len(stat_pp), :len(stat_pp)] = cov_pp
    cov_total[len(stat_pp):len(stat_pp) + len(stat_pbpb), len(stat_pp):len(stat_pp) + len(stat_pbpb)] = cov_pbpb
    cov_total[len(stat_pp) + len(stat_pbpb):, len(stat_pp) + len(stat_pbpb):] = cov_oo

    # add the correlation between pp, PbPb, OO. The three cross blocks have different shapes
    # (n_pp x n_pbpb, n_pp x n_oo and n_pbpb x n_oo), so each one needs its own loop bounds
    off_pbpb = len(stat_pp)
    off_oo = len(stat_pp) + len(stat_pbpb)

    # pp-PbPb
    for i in range(len(stat_pp)):
        for j in range(len(stat_pbpb)):
            for syst_name, rho_pp_pbpb_oo in rhos.items():
                cov_total[i][off_pbpb + j] += rho_pp_pbpb_oo["pp_pbpb_oo"] * syst_pp[syst_name][i] * syst_pbpb[syst_name][j]
            cov_total[off_pbpb + j][i] = cov_total[i][off_pbpb + j] # symmetric matrix

    # pp-OO
    for i in range(len(stat_pp)):
        for j in range(len(stat_oo)):
            for syst_name, rho_pp_pbpb_oo in rhos.items():
                cov_total[i][off_oo + j] += rho_pp_pbpb_oo["pp_pbpb_oo"] * syst_pp[syst_name][i] * syst_oo[syst_name][j]
            cov_total[off_oo + j][i] = cov_total[i][off_oo + j] # symmetric matrix

    # PbPb-OO
    for i in range(len(stat_pbpb)):
        for j in range(len(stat_oo)):
            for syst_name, rho_pp_pbpb_oo in rhos.items():
                cov_total[off_pbpb + i][off_oo + j] += rho_pp_pbpb_oo["pp_pbpb_oo"] * syst_pbpb[syst_name][i] * syst_oo[syst_name][j]
            cov_total[off_oo + j][off_pbpb + i] = cov_total[off_pbpb + i][off_oo + j] # symmetric matrix

    return cov_total

def pol0_weights(cov):
    """
    Get the linear weights of the pol0 fit.

    Args:
        cov (np.ndarray): The covariance matrix of the data points.

    Returns:
        tuple: The weight vector w and the uncertainty on the fitted constant.
    """
    cov_inv = np.linalg.inv(cov)
    A = np.ones((cov.shape[0], 1))
    param_cov = np.linalg.inv(A.T @ cov_inv @ A)
    w = np.asarray(param_cov @ (A.T @ cov_inv)).flatten()

    return w, np.sqrt(param_cov[0][0])


def covariance_factor(cov):
    """
    Get a matrix L with L L^T = cov, used to turn independent normals into correlated ones.

    Uses a Cholesky decomposition when possible, falling back to an eigenvalue
    decomposition with clipping if the covariance is not positive definite (which can
    happen for inconsistent choices of the rho's).

    Args:
        cov (np.ndarray): The covariance matrix.

    Returns:
        np.ndarray: The factor L.
    """
    try:
        return scipy.linalg.cholesky(cov, lower=True)
    except scipy.linalg.LinAlgError:
        eigenvalues, eigenvectors = np.linalg.eigh(cov)
        n_negative = np.sum(eigenvalues < 0)
        if n_negative:
            print(f"  WARNING: covariance matrix is not positive definite "
                  f"({n_negative} negative eigenvalue(s), min = {eigenvalues.min():.2e}). "
                  f"Clipping to zero: check the consistency of the rho's.")
        return eigenvectors @ np.diag(np.sqrt(np.clip(eigenvalues, 0., None)))


def sample_multivariate(mean, cov, n_toys, rng, chol=None):
    """
    Draw n_toys pseudo-measurements from a multivariate Gaussian with the given covariance.

    Args:
        mean (np.ndarray): The central values around which to fluctuate.
        cov (np.ndarray): The covariance matrix.
        n_toys (int): Number of toy experiments.
        rng (np.random.Generator): The random number generator.
        chol (np.ndarray or None): The factor of the covariance, as returned by
            covariance_factor. Pass it when drawing several chunks from the same
            covariance, so that it is not decomposed again for each of them.

    Returns:
        np.ndarray: Array of shape (len(mean), n_toys) with the pseudo-measurements stored
            as columns, so that the pol0 weights can be applied as w @ y_toys.
    """
    if chol is None:
        chol = covariance_factor(cov)

    return np.asarray(mean)[:, None] + chol @ rng.standard_normal((n_toys, len(mean))).T


# The machine has many more cores, but the toys are not allowed to take all of them
MAX_WORKERS = 50

# Set by run_toys_chunked before the pool is created, so that the workers inherit it at
# fork instead of receiving it through pickle: the statistic is often a lambda or a closure
# over the pol0 weights, which cannot be pickled, and the covariance factor is then shared
# by all the chunks of a worker instead of travelling with each of them.
_toy_context = {}


def _toys_chunk_worker(task):
    """
    Accumulate one chunk of toys, using the context inherited from the parent at fork.

    Args:
        task (tuple): The seed of this chunk and the number of toys in it.

    Returns:
        tuple: the histogram counts of the chunk, its number of extreme toys and its size.
    """
    seed, n_chunk = task
    ctx = _toy_context

    rng = np.random.default_rng(seed)
    y_toys = sample_multivariate(ctx["mean"], None, n_chunk, rng, chol=ctx["chol"])
    values = np.asarray(ctx["statistic"](y_toys))
    counts = np.histogram(np.clip(values, ctx["edges"][0], ctx["edges"][-1]),
                          bins=ctx["edges"])[0]
    n_extreme = int(np.count_nonzero(np.abs(values - ctx["center"]) >= ctx["threshold"]))

    return counts, n_extreme, n_chunk


def run_toys_chunked(mean, cov, n_toys, rng, statistic, observed, edges, center=0.,
                     chunk_size=1_000_000, desc="toys", n_workers=None):
    """
    Draw the toys in chunks, keeping only the histogram of the test statistic and the
    number of toys at least as extreme as the observed value.

    The (n_points x n_toys) array of pseudo-measurements dominates the memory and does not
    fit for the numbers of toys needed here (1e9 toys over 15 points are 120 GB), while
    both accumulators are independent of n_toys.

    The chunks are independent and their accumulators are summed, so they are distributed
    over a pool of worker processes. Each chunk draws from its own generator, spawned from
    rng in the parent, so the result depends on the seed but not on the number of workers
    nor on the order in which the chunks come back.

    Args:
        mean (np.ndarray): The central values around which to fluctuate.
        cov (np.ndarray): The covariance matrix.
        n_toys (int): Total number of toy experiments.
        rng (np.random.Generator): The random number generator.
        statistic (callable): Maps a (n_points x n_chunk) array of toys to the n_chunk
            values of the test statistic.
        observed (float): The observed value of the test statistic.
        edges (np.ndarray): The bin edges of the accumulated histogram. Values outside the
            range are clipped into the first or the last bin.
        center (float): The value the statistic is compared to: a toy is extreme when it is
            at least as far from it as the observed value.
        chunk_size (int): Number of toys drawn per chunk. It is also the unit of work given
            to a worker, so it should stay well above the cost of forwarding a chunk.
        desc (str): Description shown in the progress bar.
        n_workers (int or None): Number of worker processes, MAX_WORKERS if None, and never
            more than that. The chunks are run in the calling process if it is 1.

    Returns:
        tuple: the histogram counts over edges and the number of extreme toys.
    """
    chol = covariance_factor(cov)
    counts = np.zeros(len(edges) - 1, dtype=np.int64)
    n_extreme = 0
    threshold = abs(observed - center)

    n_chunks = (n_toys + chunk_size - 1) // chunk_size
    sizes = [min(chunk_size, n_toys - start * chunk_size) for start in range(n_chunks)]
    tasks = list(zip(rng.bit_generator.seed_seq.spawn(n_chunks), sizes))

    if n_workers is None:
        n_workers = MAX_WORKERS
    n_workers = max(1, min(n_workers, MAX_WORKERS, n_chunks, len(os.sched_getaffinity(0))))

    global _toy_context  # pylint: disable=global-statement
    _toy_context = {"mean": np.asarray(mean), "chol": chol, "statistic": statistic,
                    "edges": np.asarray(edges), "center": center, "threshold": threshold}

    with tqdm(total=n_toys, desc=desc, unit="toy", unit_scale=True) as progress:
        if n_workers == 1:
            results = map(_toys_chunk_worker, tasks)
            for chunk_counts, chunk_extreme, n_chunk in results:
                counts += chunk_counts
                n_extreme += chunk_extreme
                progress.update(n_chunk)
        else:
            # fork, so that the workers inherit the context without pickling it
            with mp.get_context("fork").Pool(n_workers) as pool:
                for chunk_counts, chunk_extreme, n_chunk in pool.imap_unordered(
                        _toys_chunk_worker, tasks, chunksize=1):
                    counts += chunk_counts
                    n_extreme += chunk_extreme
                    progress.update(n_chunk)

    return counts, n_extreme


def gaussian_histogram_edges(center, sigma, marks, n_bins=100, n_sigma=8.):
    """
    Bin edges for a statistic that is Gaussian around center with width sigma.

    The edges have to be fixed before drawing the toys, since the histogram is filled chunk
    by chunk. The range covers n_sigma on each side, beyond the reach of any number of toys
    that can realistically be run, plus the values drawn on top of the histogram.

    Args:
        center (float): The mean of the statistic.
        sigma (float): The standard deviation of the statistic.
        marks (iterable): Values that have to fall inside the range, e.g. the observed one.
        n_bins (int): Number of bins.
        n_sigma (float): Half-width of the range, in units of sigma.

    Returns:
        np.ndarray: The n_bins + 1 bin edges.
    """
    low = min([center - n_sigma * sigma] + list(marks))
    high = max([center + n_sigma * sigma] + list(marks))
    padding = 0.05 * (high - low)

    return np.linspace(low - padding, high + padding, n_bins + 1)


def kendall_histogram_edges(n_points):
    """
    Bin edges aligned to the lattice of Kendall's tau.

    Without ties tau is (concordant - discordant) / n_pairs, so it can only take the
    n_pairs + 1 values (2 k - n_pairs) / n_pairs. Giving each of them its own bin avoids
    the aliasing that a uniform binning would show for so few points.

    Args:
        n_points (int): Number of data points entering the tau.

    Returns:
        np.ndarray: The bin edges, one bin per possible value of tau.
    """
    n_pairs = n_points * (n_points - 1) // 2

    return (2. * np.arange(n_pairs + 2) - n_pairs - 1.) / n_pairs


def draw_accumulated_histogram(ax, counts, edges, n_toys, label, log=True):
    """
    Draw the histogram accumulated over the chunks, normalised as a density.

    Args:
        ax (matplotlib.axes.Axes): The axes to draw on.
        counts (np.ndarray): The counts per bin.
        edges (np.ndarray): The bin edges.
        n_toys (int): Total number of toys filled in the histogram.
        label (str): Legend entry.
        log (bool): Whether to use a logarithmic y axis.
    """
    density = counts / (n_toys * np.diff(edges))
    ax.stairs(density, edges, fill=True, alpha=0.7, label=label)
    if log:
        ax.set_yscale('log')
    # Headroom so the legend and the p-value box do not cover the toys
    positive = density[density > 0]
    ax.set_ylim(positive.min() / 2., positive.max() * (10. if log else 1.2))


def fit_pol0(y, cov):
    """Fit a constant (pol0) to the data using the covariance matrix."""
    # Invert the covariance matrix (V^-1)
    cov_inv = np.linalg.inv(cov)

    # build the data vector
    data = np.array(y)
    # Define the Design Matrix 'A' for a pol0 model (y = c)
    # This is a column vector of ones with the same length as your data
    A = np.ones((len(data), 1))

    # Calculate the covariance of the parameters: (A^T * V^-1 * A)^-1
    # For pol0, this is a 1x1 matrix containing the variance of the constant 'c'
    param_cov = np.linalg.inv(A.T @ cov_inv @ A)

    # Calculate the best fit parameter values: Param_cov * (A^T * V^-1 * Y)
    # The @ symbol is the matrix multiplication operator in Python
    theta_hat = param_cov @ (A.T @ cov_inv @ data)

    # Extract the value and error
    c_val = theta_hat[0]          # The fitted constant value
    c_err = np.sqrt(param_cov[0][0]) # The uncertainty on the fit

    return c_val, c_err


def get_significance_from_fit_to_all_data(pp_data, pbpb_data, fit_name):
    """
    Fit a constant to the combined pp and PbPb data and calculate the significance of the fit result.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
    """
    x_pp, y_pp, stat_pp, syst_pp, syst_tot_pp = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, syst_tot_pbpb = pbpb_data

    cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    cov_inv = np.linalg.inv(cov_total)

    data = np.array(y_pp + y_pbpb)
    c_val, c_err = fit_pol0(data, cov_total)


    print(f"Fit Result (pol0): {c_val:.4f} +/- {c_err:.4f}")

    # Calculate the residuals vector (Data - Model)
    # Since the model is just the constant c_val
    residuals = data - c_val

    # Chi2 = Residuals^T * V^-1 * Residuals
    chi2 = residuals.T @ cov_inv @ residuals
    ndf = len(data) - 1 # Number of points - Number of parameters

    print(f"Chi2 / NDF: {chi2:.2f} / {ndf} = {chi2/ndf:.2f}")
    # p-value calculation
    p_value = ROOT.TMath.Prob(chi2, ndf)
    print(f"p-value: {p_value:.4f}")

    # get significance of the fit result from the inverse of the normal distribution (one-tailed test)
    significance = norm.ppf(1 - p_value)
    print(f"Significance: {significance:.2f} sigma")

    fig, ax = plt.subplots(figsize=(8, 6))
    # Plotting pp and PbPb separately for clarity
    plt.errorbar(x_pp, y_pp, yerr=stat_pp, fmt='o', label='pp Data (Stat)')
    plt.errorbar(x_pbpb, y_pbpb, yerr=stat_pbpb, fmt='s', label='PbPb Data (Stat)')
    # Draw the systematic uncertainties as shaded boxes
    # Define a function to draw systematic boxes to keep code clean
    def draw_syst_boxes(ax, x, y, y_err, x_width, color, label):
        for i in range(len(x)):
            # Create a rectangle: (lower_left_x, lower_left_y), width, height
            rect = plt.Rectangle(
                (x[i] - x[i]*x_width/2, y[i] - y_err[i]), 
                x[i]*x_width, 
                2 * y_err[i],
                linewidth=0, 
                facecolor=color, 
                alpha=0.3,
                label=label if i == 0 else "" # Only add label once for the legend
            )
            ax.add_patch(rect)
    box_width = 0.2
    draw_syst_boxes(ax, x_pp, y_pp, syst_tot_pp, box_width, 'blue', 'pp Syst')
    draw_syst_boxes(ax, x_pbpb, y_pbpb, syst_tot_pbpb, box_width, 'orange', 'PbPb Syst')

    # Plot the fit band
    # We plot a horizontal line at c_val
    total_x = x_pp + x_pbpb
    plt.axhline(c_val, color='r', linestyle='--', label=f'Combined Fit: {c_val:.2f}')
    plt.fill_between([min(total_x), max(total_x)], c_val - c_err, c_val + c_err, color='r', alpha=0.3)

    # add text with the fit result and chi2/ndf
    plt.text(0.05, 0.95, f'Fit Result: {c_val:.4f} +/- {c_err:.4f}\nChi2/NDF: {chi2:.2f}/{ndf} = {chi2/ndf:.2f}\np-value: {p_value:.4f}\nSignificance: {significance:.2f} sigma', transform=plt.gca().transAxes, verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.5))

    plt.xlabel("Multiplicity")
    plt.ylabel("Ds/D+ Ratio")
    # set log scale for x axis
    plt.xscale('log')
    # set y limits
    plt.ylim(0, 0.9)
    plt.legend()
    plt.savefig((Path(__file__).parent / "outputs" / f"{fit_name}.png").resolve())

def get_significance_two_fits(pp_data, pbpb_data, fit_name):
    x_pp, y_pp, stat_pp, syst_pp, syst_tot_pp = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, syst_tot_pbpb = pbpb_data

    cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    cov_pp = cov_total[:len(x_pp), :len(x_pp)]
    cov_pbpb = cov_total[len(x_pp):, len(x_pp):]
    cov_pp_inv = np.linalg.inv(cov_pp)
    cov_pbpb_inv = np.linalg.inv(cov_pbpb)

    c_val_pp, c_err_pp = fit_pol0(y_pp, cov_pp)
    print(f"Fit Result pp (pol0): {c_val_pp:.4f} +/- {c_err_pp:.4f}")
    c_val_pbpb, c_err_pbpb = fit_pol0(y_pbpb, cov_pbpb)
    print(f"Fit Result PbPb (pol0): {c_val_pbpb:.4f} +/- {c_err_pbpb:.4f}")

    # Chi2 = Residuals^T * V^-1 * Residuals, with ndf = n_points - 1 (one free parameter)
    residuals_pp = np.array(y_pp) - c_val_pp
    chi2_pp = residuals_pp.T @ cov_pp_inv @ residuals_pp
    ndf_pp = len(y_pp) - 1
    print(f"Chi2 / NDF pp: {chi2_pp:.2f} / {ndf_pp} = {chi2_pp/ndf_pp:.2f}, "
          f"p-value: {ROOT.TMath.Prob(chi2_pp, ndf_pp):.4f}")

    residuals_pbpb = np.array(y_pbpb) - c_val_pbpb
    chi2_pbpb = residuals_pbpb.T @ cov_pbpb_inv @ residuals_pbpb
    ndf_pbpb = len(y_pbpb) - 1
    print(f"Chi2 / NDF PbPb: {chi2_pbpb:.2f} / {ndf_pbpb} = {chi2_pbpb/ndf_pbpb:.2f}, "
          f"p-value: {ROOT.TMath.Prob(chi2_pbpb, ndf_pbpb):.4f}")

    significance_uncorr = abs(c_val_pp - c_val_pbpb) / np.sqrt(c_err_pp**2 + c_err_pbpb**2)
    print(f"Significance (uncorr.): {significance_uncorr:.2f} sigma")

    fig, ax = plt.subplots(figsize=(8, 6))
    # Plotting pp and PbPb separately for clarity
    plt.errorbar(x_pp, y_pp, yerr=stat_pp, fmt='o', label='pp Data (Stat)')
    plt.errorbar(x_pbpb, y_pbpb, yerr=stat_pbpb, fmt='s', label='PbPb Data (Stat)')
    # Draw the systematic uncertainties as shaded boxes
    # Define a function to draw systematic boxes to keep code clean
    def draw_syst_boxes(ax, x, y, y_err, x_width, color, label):
        for i in range(len(x)):
            # Create a rectangle: (lower_left_x, lower_left_y), width, height
            rect = plt.Rectangle(
                (x[i] - x[i]*x_width/2, y[i] - y_err[i]), 
                x[i]*x_width, 
                2 * y_err[i],
                linewidth=0, 
                facecolor=color, 
                alpha=0.3,
                label=label if i == 0 else "" # Only add label once for the legend
            )
            ax.add_patch(rect)
    box_width = 0.2
    draw_syst_boxes(ax, x_pp, y_pp, syst_tot_pp, box_width, 'blue', 'pp Syst')
    draw_syst_boxes(ax, x_pbpb, y_pbpb, syst_tot_pbpb, box_width, 'orange', 'PbPb Syst')

    # Plot the fit band
    # We plot a horizontal line at c_val_pp and c_val_pbpb
    plt.axhline(c_val_pp, color='r', linestyle='--', label=f'pp fit: {c_val_pp:.2f}')
    plt.fill_between([min(x_pp), max(x_pp)], c_val_pp - c_err_pp, c_val_pp + c_err_pp, color='r', alpha=0.3)
    plt.axhline(c_val_pbpb, color='g', linestyle='--', label=f'PbPb fit: {c_val_pbpb:.2f}')
    plt.fill_between([min(x_pbpb), max(x_pbpb)], c_val_pbpb - c_err_pbpb, c_val_pbpb + c_err_pbpb, color='g', alpha=0.3)

    # add text with the fit result and chi2/ndf
    plt.text(0.05, 0.95, f'pp fit result: {c_val_pp:.4f} +/- {c_err_pp:.4f} (Chi2/NDF: {chi2_pp:.2f}/{ndf_pp} = {chi2_pp/ndf_pp:.2f})\nPbPb fit result: {c_val_pbpb:.4f} +/- {c_err_pbpb:.4f} (Chi2/NDF: {chi2_pbpb:.2f}/{ndf_pbpb} = {chi2_pbpb/ndf_pbpb:.2f})\nSignificance (uncorr.): {significance_uncorr:.2f} sigma', transform=plt.gca().transAxes, verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.5))

    plt.xlabel("Multiplicity")
    plt.ylabel("Ds/D+ Ratio")
    # set log scale for x axis
    plt.xscale('log')
    # set y limits
    plt.ylim(0, 0.9)
    plt.legend()
    plt.savefig((Path(__file__).parent / "outputs" / f"{fit_name}.png").resolve())

def toy_mc_rho_confidence_intervals(pp_data, pbpb_data, fit_name, n_toys=1000):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        fit_name (str): Name of the fit for saving the plot.
        n_toys (int): Number of toy experiments to perform.
    """

    x_pp, y_pp, stat_pp, syst_pp, syst_tot_pp = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, syst_tot_pbpb = pbpb_data

    significance_distribution = []
    for i in range(n_toys):
        # Sample the rhos from the confidence intervals
        rhos_sampled = {}
        for syst_name, syst_rhos in rhos_confidence_intervals.items():
            rhos_sampled[syst_name] = {}
            for key, (low, high) in syst_rhos.items():
                rhos_sampled[syst_name][key] = np.random.uniform(low, high)

        cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos_sampled)
        cov_pp = cov_total[:len(x_pp), :len(x_pp)]
        cov_pbpb = cov_total[len(x_pp):, len(x_pp):]

        c_val_pp, c_err_pp = fit_pol0(y_pp, cov_pp)
        c_val_pbpb, c_err_pbpb = fit_pol0(y_pbpb, cov_pbpb)

        significance_uncorr = abs(c_val_pp - c_val_pbpb) / np.sqrt(c_err_pp**2 + c_err_pbpb**2)
        significance_distribution.append(significance_uncorr)

    # Draw the histogram of the significance distribution
    plt.figure(figsize=(8, 6))
    plt.hist(significance_distribution, bins=30, density=True, alpha=0.7, color='blue')
    plt.xlabel("Significance")
    plt.ylabel("Probability Density")
    plt.title(fr"Significance Distribution from {n_toys} Toy MC Experiments (with different $\rho$)")
    plt.grid()
    plt.savefig((Path(__file__).parent / "outputs" / f"significance_distribution_{fit_name}_{n_toys}.png").resolve())
    plt.close()


def toy_mc_mean_pbpb_pp_fixed(pp_data, pbpb_data, label, n_toys=100000, seed=42,
                              chunk_size=1_000_000):
    """
    Test H0 (true PbPb ratio = true pp ratio) with the pp reference assumed exact.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.

    Returns:
        tuple: toys, observed value, H0 reference, p-value and significance.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    n_pp, n_pbpb = len(x_pp), len(x_pbpb)

    cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]
    cov_pbpb = cov_total[n_pp:, n_pp:]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)
    w_pbpb, err_pbpb = pol0_weights(cov_pbpb)

    c_val_pp = w_pp @ np.array(y_pp)
    c_val_pbpb = w_pbpb @ np.array(y_pbpb)

    # The pol0 coefficient of the toys is Gaussian around c_val_pp with width err_pbpb
    edges = gaussian_histogram_edges(c_val_pp, err_pbpb, [c_val_pp, c_val_pbpb])
    counts, n_extreme = run_toys_chunked(
        np.full(n_pbpb, c_val_pp), cov_pbpb, n_toys, rng,
        statistic=lambda y_toys: w_pbpb @ y_toys, observed=c_val_pbpb, edges=edges,
        center=c_val_pp, chunk_size=chunk_size, desc="pp fixed")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[pp fixed] p-value = {p_value:.2e} "
          f"-> significance = {significance:.2f} sigma")

    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys,
                               f'Pol0 fit to {n_toys} PbPb toys (using pp reference)')
    ax.axvline(c_val_pbpb, color='k', linestyle='--', lw=2, label=f'Observed: {c_val_pbpb:.4f}')
    ax.axvline(c_val_pp, color='g', linestyle=':', lw=2, label=f'pp: {c_val_pp:.4f}')
    ax.set_xlabel("pol0 coefficient")
    ax.set_ylabel("Probability Density")
    ax.set_title("pp fixed")
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig((Path(__file__).parent / "outputs" / f"{label}_{n_toys}.png").resolve())
    plt.close(fig)


def toy_mc_mean_pbpb_both_fluctuate(pp_data, pbpb_data, label, n_toys=100000, seed=42,
                                    chunk_size=1_000_000):
    """
    Test H0 (true PbPb ratio = true pp ratio) letting both systems fluctuate.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.

    Returns:
        tuple: toys, observed value, H0 reference, p-value and significance.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    n_pp, n_pbpb = len(x_pp), len(x_pbpb)

    cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]
    cov_pbpb = cov_total[n_pp:, n_pp:]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)
    w_pbpb, err_pbpb = pol0_weights(cov_pbpb)

    c_val_pp = w_pp @ np.array(y_pp)
    c_val_pbpb = w_pbpb @ np.array(y_pbpb)

    delta_obs = c_val_pbpb - c_val_pp
    print(f"Observed difference PbPb - pp: {delta_obs:+.4f}")

    # Under H0 delta is Gaussian around 0, with the width given by the weights of the two
    # fits applied to the full covariance (the pp/PbPb correlation included)
    delta_weights = np.concatenate([-w_pp, w_pbpb])
    err_delta = np.sqrt(delta_weights @ cov_total @ delta_weights)
    edges = gaussian_histogram_edges(0., err_delta, [delta_obs])

    # The common true value is irrelevant for delta
    counts, n_extreme = run_toys_chunked(
        np.full(n_pp + n_pbpb, c_val_pp), cov_total, n_toys, rng,
        statistic=lambda y_toys: w_pbpb @ y_toys[n_pp:, :] - w_pp @ y_toys[:n_pp, :],
        observed=delta_obs, edges=edges, chunk_size=chunk_size, desc="both fluctuating")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
          f"-> significance = {significance:.2f} sigma")


    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys,
                               f'Pol0 fits to {n_toys} pp and PbPb toys (using pp reference)')
    ax.axvline(delta_obs, color='k', linestyle='--', lw=2, label=f'Observed: {delta_obs:.4f}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.set_xlabel("difference in pol0 coefficients")
    ax.set_ylabel("Probability Density")
    ax.set_title("pp also fluctuating")
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig((Path(__file__).parent / "outputs" / f"{label}_{n_toys}.png").resolve())
    plt.close(fig)

    return significance


def _rho_significance_worker(task, y_pp, y_pbpb, n_toys, chunk_size=1_000_000):
    """
    Significance of the pp/PbPb difference for one sampled set of rho's.

    Args:
        task (tuple): The covariance matrix and the seed for this iteration.
        y_pp (list): The pp central values.
        y_pbpb (list): The PbPb central values.
        n_toys (int): Number of toy experiments.
        chunk_size (int): Number of toys drawn per chunk.

    Returns:
        float: the significance in sigma.
    """
    cov_total, seed = task

    rng = np.random.default_rng(seed)
    n_pp, n_pbpb = len(y_pp), len(y_pbpb)
    w_pp, _ = pol0_weights(cov_total[:n_pp, :n_pp])
    w_pbpb, _ = pol0_weights(cov_total[n_pp:, n_pp:])

    c_val_pp = w_pp @ np.array(y_pp)
    delta_obs = w_pbpb @ np.array(y_pbpb) - c_val_pp

    # The common true value is irrelevant for delta
    mean = np.full(n_pp + n_pbpb, c_val_pp)
    chol = covariance_factor(cov_total)
    n_extreme = 0
    for start in range(0, n_toys, chunk_size):
        y_toys = sample_multivariate(mean, cov_total, min(chunk_size, n_toys - start), rng,
                                     chol=chol)
        delta_toys = w_pbpb @ y_toys[n_pp:, :] - w_pp @ y_toys[:n_pp, :]
        n_extreme += np.sum(np.abs(delta_toys) >= abs(delta_obs))

    # With no extreme toy the p-value is only bounded from above: quote the bound
    p_value = max(n_extreme / n_toys, 1. / n_toys)

    return norm.ppf(1 - p_value/2)  # two-tailed test


def toy_mc_mean_pbpb_both_fluctuate_rho_confidence_intervals(
        pp_data, pbpb_data, label, n_rho_samples=10000, n_toys=50000000, seed=42,
        n_workers=None):
    """
    Spread of the pp/PbPb significance when the rho's are varied in their allowed ranges.

    For each of the n_rho_samples the rho's are drawn uniformly in their confidence
    intervals, the full covariance is rebuilt with those rho's and the significance of the
    pp/PbPb difference is recomputed. The rho samples are independent, so they are
    distributed over a pool of worker processes.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        label (str): Label for the plot files.
        n_rho_samples (int): Number of sampled sets of rho's.
        n_toys (int): Toys per rho sample. This caps the significance that can be resolved,
            since a p-value below 1/n_toys cannot be measured: 1e6 toys saturate at about
            4.9 sigma, 1e7 at about 5.3 sigma.
        seed (int): Seed of the random number generator, for reproducibility.
        n_workers (int or None): Number of worker processes.
    """
    _, y_pp, stat_pp, syst_pp, _ = pp_data
    _, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data

    # Sample all the rho sets up front, from a single seeded generator, so that the result
    # is reproducible and independent of how the work is spread over the workers
    rng = np.random.default_rng(seed)
    child_seeds = rng.bit_generator.seed_seq.spawn(n_rho_samples)
    tasks, n_rejected = [], 0
    for child_seed in child_seeds:
        while True:
            rhos_sampled = {}
            for syst_name, syst_rhos in rhos_confidence_intervals.items():
                rhos_sampled[syst_name] = {}
                for key, (low, high) in syst_rhos.items():
                    rhos_sampled[syst_name][key] = rng.uniform(low, high)
            cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb,
                                                rhos_sampled)
            try:
                scipy.linalg.cholesky(cov_total, lower=True)
                break
            except scipy.linalg.LinAlgError:
                n_rejected += 1
        tasks.append((cov_total, child_seed))

    n_drawn = n_rho_samples + n_rejected
    print(f"[rho scan] {n_rejected}/{n_drawn} ({100.*n_rejected/n_drawn:.1f}%) of the drawn "
          f"rho sets were rejected as not positive definite")

    worker = partial(_rho_significance_worker, y_pp=y_pp, y_pbpb=y_pbpb, n_toys=n_toys)

    if n_workers is None:
        n_workers = 100
    n_workers = max(1, min(n_workers, n_rho_samples))

    if n_workers == 1:
        significance_distribution = [worker(task) for task in tqdm(tasks, desc="rho scan")]
    else:
        with mp.get_context("fork").Pool(n_workers) as pool:
            chunksize = max(1, n_rho_samples // (8 * n_workers))
            significance_distribution = list(tqdm(
                pool.imap(worker, tasks, chunksize=chunksize),
                total=n_rho_samples, desc="rho scan", unit="rho"))

    significance_distribution = np.array(significance_distribution)
    low, median, high = np.percentile(significance_distribution, [2.5, 50., 97.5])
    print(f"[rho scan, {n_rho_samples} samples] significance = {median:.2f} sigma (median), "
          f"95% range [{low:.2f}, {high:.2f}], "
          f"min = {significance_distribution.min():.2f}, "
          f"max = {significance_distribution.max():.2f}")

    # Draw the histogram of the significance distribution
    plt.figure(figsize=(8, 6))
    plt.hist(significance_distribution, bins=30, density=True, alpha=0.7, color='blue')
    plt.axvline(median, color='k', linestyle='--', lw=2, label=f'median: {median:.2f}$\\sigma$')
    plt.axvline(low, color='k', linestyle=':', lw=1.5, label=f'95% range: [{low:.2f}, {high:.2f}]$\\sigma$')
    plt.axvline(high, color='k', linestyle=':', lw=1.5)
    plt.xlabel("Significance")
    plt.ylabel("Probability Density")
    plt.title(fr"Significance Distribution from {n_rho_samples} Toy MC Experiments (with different $\rho$)")
    plt.legend()
    plt.grid()
    plt.savefig((Path(__file__).parent / "outputs" / f"significance_distribution_two_fits_both_fluctuate_{label}_{n_rho_samples}.png").resolve())
    plt.close()


def analytic_delta_significance(y_pp, y_pbpb, cov_total):
    """
    Significance of the pp/PbPb difference of the two pol0 fits, in closed form.

    Both pol0 coefficients are linear in the data, with weights that depend only on the
    covariance, so their difference is a fixed linear functional of the data vector. Under
    the Gaussian assumption already made when drawing the toys, that difference is then
    exactly Gaussian: its width is the same weights contracted with the full covariance
    (the pp/PbPb correlation included), and its mean under H0 is zero for any common true
    value, since the weights of each pol0 sum to one. This is the same quantity the toys of
    toy_mc_mean_pbpb_both_fluctuate estimate, without the sampling error and without the
    floor at a p-value of 1/n_toys.

    Args:
        y_pp (list): The pp central values.
        y_pbpb (list): The PbPb central values.
        cov_total (np.ndarray): The covariance matrix of the two systems stacked.

    Returns:
        tuple: the observed difference, its uncertainty and the significance in sigma.
    """
    n_pp = len(y_pp)
    w_pp, _ = pol0_weights(cov_total[:n_pp, :n_pp])
    w_pbpb, _ = pol0_weights(cov_total[n_pp:, n_pp:])

    delta = w_pbpb @ np.asarray(y_pbpb) - w_pp @ np.asarray(y_pp)
    delta_weights = np.concatenate([-w_pp, w_pbpb])
    err_delta = np.sqrt(delta_weights @ cov_total @ delta_weights)

    return delta, err_delta, abs(delta) / err_delta


def analytic_significance_rho_confidence_intervals(pp_data, pbpb_data, label,
                                                   n_rho_samples=100000, seed=42):
    """
    Spread of the pp/PbPb significance when the rho's are varied in their allowed ranges,
    with the significance of each rho set taken from the analytic Gaussian instead of toys.

    Same scan as toy_mc_mean_pbpb_both_fluctuate_rho_confidence_intervals: for each of the
    n_rho_samples the rho's are drawn uniformly in their confidence intervals and the full
    covariance is rebuilt with them. Since the significance is then just a ratio of two
    numbers, no toys are needed per rho set, so the scan is not capped at the significance
    that a finite number of toys can resolve and many more rho sets can be afforded.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        label (str): Label for the plot files.
        n_rho_samples (int): Number of sampled sets of rho's.
        seed (int): Seed of the random number generator, for reproducibility.

    Returns:
        np.ndarray: The significance of each sampled set of rho's.
    """
    _, y_pp, stat_pp, syst_pp, _ = pp_data
    _, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data

    # The significance for the rho's currently set in the script, drawn on top of the scan
    cov_nominal = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    delta_nom, err_nom, signif_nom = analytic_delta_significance(y_pp, y_pbpb, cov_nominal)
    print(f"[analytic rho scan] nominal rho's: delta = {delta_nom:+.4f} +/- {err_nom:.4f} "
          f"-> significance = {signif_nom:.2f} sigma, "
          f"p-value = {2. * norm.sf(signif_nom):.2e}")

    rng = np.random.default_rng(seed)
    significance_distribution = np.empty(n_rho_samples)
    n_rejected = 0
    for i in tqdm(range(n_rho_samples), desc="rho scan", unit="rho"):
        while True:
            rhos_sampled = {}
            for syst_name, syst_rhos in rhos_confidence_intervals.items():
                rhos_sampled[syst_name] = {}
                for key, (low, high) in syst_rhos.items():
                    rhos_sampled[syst_name][key] = rng.uniform(low, high)
            cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb,
                                                rhos_sampled)
            # The same rejection as in the toy version: a covariance that is not positive
            # definite is an inconsistent set of rho's, not a physical configuration
            try:
                scipy.linalg.cholesky(cov_total, lower=True)
                break
            except scipy.linalg.LinAlgError:
                n_rejected += 1

        significance_distribution[i] = analytic_delta_significance(y_pp, y_pbpb, cov_total)[2]

    n_drawn = n_rho_samples + n_rejected
    print(f"[analytic rho scan] {n_rejected}/{n_drawn} ({100.*n_rejected/n_drawn:.1f}%) of "
          f"the drawn rho sets were rejected as not positive definite")

    low, median, high = np.percentile(significance_distribution, [2.5, 50., 97.5])
    print(f"[analytic rho scan, {n_rho_samples} samples] significance = {median:.2f} sigma "
          f"(median), 95% range [{low:.2f}, {high:.2f}], "
          f"min = {significance_distribution.min():.2f}, "
          f"max = {significance_distribution.max():.2f}")
    print(f"[analytic rho scan] p-value = {2. * norm.sf(median):.2e} (median), "
          f"worst case = {2. * norm.sf(significance_distribution.min()):.2e}")

    plt.figure(figsize=(8, 6))
    plt.hist(significance_distribution, bins=50, density=True, alpha=0.7, color='blue')
    # plt.axvline(median, color='k', linestyle='--', lw=2, label=f'median: {median:.2f}$\\sigma$')
    # plt.axvline(low, color='k', linestyle=':', lw=1.5, label=f'95% range: [{low:.2f}, {high:.2f}]$\\sigma$')
    # plt.axvline(high, color='k', linestyle=':', lw=1.5)
    plt.axvline(signif_nom, color='k', linestyle='--', lw=2)
    plt.xlabel("Significance")
    plt.ylabel("Probability Density")
    plt.title(fr"Significance from {n_rho_samples} sampled $\rho$ sets")
    plt.legend()
    plt.grid()
    plt.savefig((Path(__file__).parent / "outputs" /
                 f"significance_distribution_analytic_{label}_{n_rho_samples}.png").resolve())
    plt.close()

    return significance_distribution


def kendalltau(y):
    """Get Kenadll's tau from an ordered set of data"""
    y = np.asarray(y)
    is_single_set = y.ndim == 1
    if is_single_set:
        y = y[:, None]

    n = y.shape[0]
    num = np.zeros(y.shape[1], dtype=np.int32)
    den = np.zeros(y.shape[1], dtype=np.int32)
    for i in range(n):
        for j in range(i + 1, n):
            concordant = y[j] > y[i]
            discordant = y[j] < y[i]
            num += concordant
            num -= discordant
            den += concordant
            den += discordant

    tau = num / den

    return tau[0] if is_single_set else tau

def spearman_rho(y):
    """Get Spearman's rho of an ordered set of data against its position"""
    y = np.asarray(y)
    if y.ndim == 1:
        return spearmanr(np.arange(y.shape[0]), y).statistic

    n = y.shape[0]
    # rank of each point = how many points of the same set are below it
    ranks = np.zeros(y.shape, dtype=np.int16)
    for i in range(n):
        for j in range(i + 1, n):
            below = y[j] < y[i]
            ranks[i] += below
            ranks[j] += ~below

    d = ranks - np.arange(n, dtype=np.int16)[:, None]
    d2 = np.einsum('ij,ij->j', d, d, dtype=np.int64)

    return 1. - 6. * d2 / (n * (n * n - 1))

def theil_sen_slope(x, y):
    """
    Get the Theil-Sen slope of a set of data against x.

    Unlike Kendall's tau and Spearman's rho this statistic needs the abscissae, so it is
    bound to them with functools.partial before being handed to run_toys_chunked.

    Args:
        x (np.ndarray): The n abscissae, shared by every toy.
        y (np.ndarray): Either a single set of n ordinates or a (n x n_toys) chunk of toys
            stored as columns, as produced by sample_multivariate.

    Returns:
        The slope of the single set, or the array of the n_toys slopes.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    i, j = np.triu_indices(x.shape[0], k=1)
    dx = x[j] - x[i]
    # pairs at the same x give no slope
    keep = dx != 0.
    i, j, dx = i[keep], j[keep], dx[keep]

    if y.ndim == 1:
        return np.median((y[j] - y[i]) / dx)

    # (n_pairs x n_toys): the median is taken over the pairs, separately for each toy
    slopes = (y[j] - y[i]) / dx[:, None]

    return np.median(slopes, axis=0, overwrite_input=True)

def order_data_by_x(data):
    """Order the data by x values for Kendall's tau calculation."""
    x, y, stat, syst, _ = data
    order = np.argsort(x)
    x_ordered = np.array(x)[order]
    y_ordered = np.array(y)[order]
    stat_ordered = np.array(stat)[order]
    syst_ordered = {k: np.array(v)[order] for k, v in syst.items()}
    return x_ordered, y_ordered, stat_ordered, syst_ordered

def toy_mc_kendall_single_system(data, label, n_toys=100000, seed=42, chunk_size=1_000_000):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    Args:
        data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.
    """
    rng = np.random.default_rng(seed)
    x, y, stat, syst, _ = data
    # we order the points in increasing multiplicity for Kendall's tau
    x, y, stat, syst = order_data_by_x(data)

    n = len(x)

    cov = build_covariance_matrix(stat, syst, stat, syst, rhos)[:n, :n]

    # These are always the same for all fits
    w, err = pol0_weights(cov)

    c_val = w @ np.array(y)

    observed_tau = kendalltau(y)
    print(f"Observed Kendall's tau: {observed_tau:.4f}")

    edges = kendall_histogram_edges(n)
    counts, n_extreme = run_toys_chunked(
        np.full(n, c_val), cov, n_toys, rng, statistic=kendalltau, observed=observed_tau,
        edges=edges, chunk_size=chunk_size, desc=f"kendall {label}")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
            f"-> significance = {significance:.2f} sigma")

    # Draw the histogram of the Kendall's tau distribution
    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys, f"{n_toys} toys", log=False)
    ax.axvline(observed_tau, color='k', linestyle='--', lw=2, label=f'Observed: {observed_tau:.4f}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    plt.xlabel("Kendall's tau")
    plt.ylabel("Probability Density")
    plt.title(fr"Kendall's tau Distribution from {n_toys} Toy MC Experiments")
    plt.savefig((Path(__file__).parent / "outputs" / f"kendall_tau_distribution_{label}_{n_toys}.png").resolve())
    plt.close()

def toy_mc_kendall_tau(pp_data, pbpb_data, label, n_toys=100000, seed=42,
                       chunk_size=1_000_000):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    # we order the points in increasing multiplicity for Kendall's tau
    x_pp, y_pp, stat_pp, syst_pp = order_data_by_x(pp_data)
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb = order_data_by_x(pbpb_data)

    n_pp = len(x_pp)
    n_pbpb = len(x_pbpb)

    cov_total = build_covariance_matrix(stat_pp, syst_pp, stat_pbpb, syst_pbpb, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)

    c_val_pp = w_pp @ np.array(y_pp)

    order_tot = np.argsort(np.concatenate([x_pp, x_pbpb]))
    y_tot = np.concatenate([y_pp, y_pbpb])[order_tot]
    cov_sorted = cov_total[np.ix_(order_tot, order_tot)]

    observed_tau = kendalltau(y_tot)
    print(f"Observed Kendall's tau: {observed_tau:.4f}")

    edges = kendall_histogram_edges(n_pp + n_pbpb)
    counts, n_extreme = run_toys_chunked(
        np.full(n_pp + n_pbpb, c_val_pp), cov_sorted, n_toys, rng, statistic=kendalltau,
        observed=observed_tau, edges=edges, chunk_size=chunk_size, desc=f"kendall {label}")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
            f"-> significance = {significance:.2f} sigma")

    # Draw the histogram of the Kendall's tau distribution
    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys, f"{n_toys} toys", log=True)
    ax.axvline(observed_tau, color='k', linestyle='--', lw=2, label=f'Observed: {observed_tau:.4f}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    plt.xlabel("Kendall's tau")
    plt.ylabel("Probability Density")
    plt.title(fr"Kendall's tau Distribution from {n_toys} Toy MC Experiments")
    plt.savefig((Path(__file__).parent / "outputs" / f"kendall_tau_distribution_{label}_{n_toys}.png").resolve())
    plt.close()

def toy_mc_kendall_tau_oo(pp_data, pbpb_data, oo_data, label, n_toys=100000, seed=42,
                          chunk_size=1_000_000):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        oo_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for oo data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    x_oo, y_oo, stat_oo, syst_oo, _ = oo_data
    # we order the points in increasing multiplicity for Kendall's tau
    x_pp, y_pp, stat_pp, syst_pp = order_data_by_x(pp_data)
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb = order_data_by_x(pbpb_data)
    x_oo, y_oo, stat_oo, syst_oo = order_data_by_x(oo_data)

    n_pp = len(x_pp)
    n_pbpb = len(x_pbpb)
    n_oo = len(x_oo)

    cov_total = build_covariance_matrix_with_oo(stat_pp, syst_pp, stat_pbpb, syst_pbpb, stat_oo, syst_oo, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)

    c_val_pp = w_pp @ np.array(y_pp)

    order_tot = np.argsort(np.concatenate([x_pp, x_pbpb, x_oo]))
    x_tot = np.concatenate([x_pp, x_pbpb, x_oo])[order_tot]
    y_tot = np.concatenate([y_pp, y_pbpb, y_oo])[order_tot]
    stat_tot = np.concatenate([stat_pp, stat_pbpb, stat_oo])[order_tot]
    # order the systematic uncertainties in the same way
    syst_tot = {}
    for k in syst_pp.keys():
        syst_tot[k] = np.concatenate([syst_pp[k], syst_pbpb[k], syst_oo[k]])[order_tot]

    cov_sorted = cov_total[np.ix_(order_tot, order_tot)]

    observed_tau = kendalltau(y_tot)
    print(f"Observed Kendall's tau: {observed_tau:.4f}")

    edges = kendall_histogram_edges(n_pp + n_pbpb + n_oo)
    counts, n_extreme = run_toys_chunked(
        np.full(n_pp + n_pbpb + n_oo, c_val_pp), cov_sorted, n_toys, rng,
        statistic=kendalltau, observed=observed_tau, edges=edges, chunk_size=chunk_size,
        desc=f"kendall {label}")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
            f"-> significance = {significance:.2f} sigma")

    # Draw the histogram of the Kendall's tau distribution
    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys, f"{n_toys} toys")
    ax.axvline(observed_tau, color='k', linestyle='--', lw=2, label=f'Observed: {observed_tau:.4f}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    plt.xlabel("Kendall's tau")
    plt.ylabel("Probability Density")
    plt.title(fr"Kendall's tau Distribution from {n_toys} Toy MC Experiments")
    plt.savefig((Path(__file__).parent / "outputs" / f"kendall_tau_distribution_{label}_{n_toys}.png").resolve())
    plt.close()

def toy_mc_spearman_tau_oo(pp_data, pbpb_data, oo_data, label, n_toys=100000, seed=42,
                           chunk_size=1_000_000):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        oo_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for oo data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    x_oo, y_oo, stat_oo, syst_oo, _ = oo_data
    # we order the points in increasing multiplicity for Spearman's rho
    x_pp, y_pp, stat_pp, syst_pp = order_data_by_x(pp_data)
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb = order_data_by_x(pbpb_data)
    x_oo, y_oo, stat_oo, syst_oo = order_data_by_x(oo_data)

    n_pp = len(x_pp)
    n_pbpb = len(x_pbpb)
    n_oo = len(x_oo)

    cov_total = build_covariance_matrix_with_oo(stat_pp, syst_pp, stat_pbpb, syst_pbpb, stat_oo, syst_oo, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)

    c_val_pp = w_pp @ np.array(y_pp)

    order_tot = np.argsort(np.concatenate([x_pp, x_pbpb, x_oo]))
    x_tot = np.concatenate([x_pp, x_pbpb, x_oo])[order_tot]
    y_tot = np.concatenate([y_pp, y_pbpb, y_oo])[order_tot]
    stat_tot = np.concatenate([stat_pp, stat_pbpb, stat_oo])[order_tot]
    # order the systematic uncertainties in the same way
    syst_tot = {}
    for k in syst_pp.keys():
        syst_tot[k] = np.concatenate([syst_pp[k], syst_pbpb[k], syst_oo[k]])[order_tot]

    cov_sorted = cov_total[np.ix_(order_tot, order_tot)]

    observed_rho = spearman_rho(y_tot)
    print(f"Observed Spearman's rho: {observed_rho:.4f}")

    # Spearman's rho is bounded, so the histogram can cover its full range
    edges = np.linspace(-1., 1., 31)
    counts, n_extreme = run_toys_chunked(
        np.full(n_pp + n_pbpb + n_oo, c_val_pp), cov_sorted, n_toys, rng,
        statistic=spearman_rho, observed=observed_rho, edges=edges, chunk_size=chunk_size,
        desc=f"spearman {label}")

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
            f"-> significance = {significance:.2f} sigma")

    # Draw the histogram of the Spearman's rho distribution
    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys, f"{n_toys} toys")
    ax.axvline(observed_rho, color='k', linestyle='--', lw=2, label=f'Observed: {observed_rho:.4f}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    plt.xlabel("Spearman's rho")
    plt.ylabel("Probability Density")
    plt.title(fr"Spearman's rho Distribution from {n_toys} Toy MC Experiments")
    plt.savefig((Path(__file__).parent / "outputs" / f"spearman_rho_distribution_{label}_{n_toys}.png").resolve())
    plt.close()


def toy_mc_theil_sen_slope_oo(pp_data, pbpb_data, oo_data, label, n_toys=100000, seed=42,
                           chunk_size=20_000, n_workers=None):
    """
    Perform a toy Monte Carlo study to get the significance assuming pbpb points to have same values as pp points.

    The test statistic is the Theil-Sen slope of the ratio against the multiplicity, whose
    null value is 0 since under H0 every point fluctuates around the same pp constant.

    The chunk size is much smaller than for tau and rho because the slope needs the
    n_points * (n_points - 1) / 2 pairwise slopes of every toy at once, 153 numbers per toy
    for the 18 points of pp + PbPb + OO, held by each worker at the same time. Chunks of
    20k keep that array to 24 MB per worker, which measures fastest: larger chunks only
    stream more memory for the same work.

    Args:
        pp_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for pp data.
        pbpb_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for PbPb data.
        oo_data (tuple): A tuple containing x values, y values, statistical uncertainties, systematic uncertainties, and total systematic uncertainties for oo data.
        label (str): Label for the plot files.
        n_toys (int): Number of toy experiments to perform.
        seed (int): Seed of the random number generator, for reproducibility.
        chunk_size (int): Number of toys drawn per chunk.
        n_workers (int or None): Number of worker processes, MAX_WORKERS if None.
    """
    rng = np.random.default_rng(seed)
    x_pp, y_pp, stat_pp, syst_pp, _ = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, _ = pbpb_data
    x_oo, y_oo, stat_oo, syst_oo, _ = oo_data
    # we order the points in increasing multiplicity for Spearman's rho
    x_pp, y_pp, stat_pp, syst_pp = order_data_by_x(pp_data)
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb = order_data_by_x(pbpb_data)
    x_oo, y_oo, stat_oo, syst_oo = order_data_by_x(oo_data)

    n_pp = len(x_pp)
    n_pbpb = len(x_pbpb)
    n_oo = len(x_oo)

    cov_total = build_covariance_matrix_with_oo(stat_pp, syst_pp, stat_pbpb, syst_pbpb, stat_oo, syst_oo, rhos)
    cov_pp = cov_total[:n_pp, :n_pp]

    # These are always the same for all fits
    w_pp, err_pp = pol0_weights(cov_pp)

    c_val_pp = w_pp @ np.array(y_pp)

    order_tot = np.argsort(np.concatenate([x_pp, x_pbpb, x_oo]))
    x_tot = np.concatenate([x_pp, x_pbpb, x_oo])[order_tot]
    y_tot = np.concatenate([y_pp, y_pbpb, y_oo])[order_tot]
    stat_tot = np.concatenate([stat_pp, stat_pbpb, stat_oo])[order_tot]
    # order the systematic uncertainties in the same way
    syst_tot = {}
    for k in syst_pp.keys():
        syst_tot[k] = np.concatenate([syst_pp[k], syst_pbpb[k], syst_oo[k]])[order_tot]

    cov_sorted = cov_total[np.ix_(order_tot, order_tot)]

    mean_h0 = np.full(n_pp + n_pbpb + n_oo, c_val_pp)
    # the statistic needs the abscissae, which are the same for the data and for every toy
    statistic = partial(theil_sen_slope, x_tot)

    observed_slope = statistic(y_tot)
    print(f"Observed Theil-Sen slope: {observed_slope:.3e}")

    # unlike tau and rho the slope is not bounded, and its scale is set by the units of x,
    # so the range of the histogram is taken from a small pilot sample
    sigma_pilot = np.std(statistic(sample_multivariate(mean_h0, cov_sorted, 10000, rng)))
    edges = gaussian_histogram_edges(0., sigma_pilot, [observed_slope])

    counts, n_extreme = run_toys_chunked(
        mean_h0, cov_sorted, n_toys, rng,
        statistic=statistic, observed=observed_slope, edges=edges, chunk_size=chunk_size,
        desc=f"theil_sen {label}", n_workers=n_workers)

    p_value = n_extreme / n_toys
    significance = norm.ppf(1 - p_value/2)  # two-tailed test
    print(f"[both fluctuating] p-value = {p_value:.2e} "
            f"-> significance = {significance:.2f} sigma")

    # Draw the histogram of the Theil-Sen slope distribution
    fig, ax = plt.subplots(figsize=(8, 6))
    draw_accumulated_histogram(ax, counts, edges, n_toys, f"{n_toys} toys")
    ax.axvline(observed_slope, color='k', linestyle='--', lw=2,
               label=f'Observed: {observed_slope:.3e}')
    ax.axvline(0., color='g', linestyle=':', lw=2, label='$H_0$: 0')
    ax.text(0.03, 0.97,
            f'p-value = {p_value:.2e}\nsignificance = {significance:.2f}$\\sigma$',
            transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(alpha=0.3)

    plt.xlabel("Theil-Sen slope")
    plt.ylabel("Probability Density")
    plt.title(fr"Theil-Sen slope Distribution from {n_toys} Toy MC Experiments")
    plt.savefig((Path(__file__).parent / "outputs" / f"theil_sen_slope_distribution_{label}_{n_toys}.png").resolve())
    plt.close()

if __name__ == "__main__":
    if not Path(__file__).parent.joinpath("outputs").exists():
        Path(__file__).parent.joinpath("outputs").mkdir()

    pp_data = get_data("pp")
    pbpb_data = get_data("pbpb")
    oo_data = get_data("oo")

    x_pp, y_pp, stat_pp, syst_pp, syst_tot_pp = pp_data
    x_pbpb, y_pbpb, stat_pbpb, syst_pbpb, syst_tot_pbpb = pbpb_data
    x_oo, y_oo, stat_oo, syst_oo, syst_tot_oo = oo_data
    syst_pbpb_central = {k: v[:len(x_pbpb)-3] for k, v in syst_pbpb.items()}
    pbpb_data_central = (x_pbpb[:len(x_pbpb)-3], y_pbpb[:len(x_pbpb)-3], stat_pbpb[:len(x_pbpb)-3], syst_pbpb_central, syst_tot_pbpb[:len(x_pbpb)-3])

    syst_pbpb_peripheral = {k: v[-3:] for k, v in syst_pbpb.items()}
    pbpb_data_peripheral = (x_pbpb[-3:], y_pbpb[-3:], stat_pbpb[-3:], syst_pbpb_peripheral, syst_tot_pbpb[-3:])

    print("Fitting a constant to the combined pp and PbPb data...")
    get_significance_from_fit_to_all_data(pp_data, pbpb_data, "combined_fit")
    print()

    print("Fitting a constant to the combined pp and most central PbPb data...")
    get_significance_from_fit_to_all_data(pp_data, pbpb_data_central, "combined_fit_central")
    print()

    print("Fitting a constant to pp and another to PbPb data...")
    get_significance_two_fits(pp_data, pbpb_data, "two_fits")
    print()

    print("Fitting a constant to pp and another to central PbPb data...")
    get_significance_two_fits(pp_data, pbpb_data_central, "two_fits_central")
    print()

    print("Performing toy Monte Carlo study to get significance distribution given the different correlations...")
    toy_mc_rho_confidence_intervals(pp_data, pbpb_data, "combined", n_toys=10000)    
    print()

    print("Performing toy Monte Carlo study to get significance distribution given the different correlations...")
    toy_mc_rho_confidence_intervals(pp_data, pbpb_data_central, "combined_central", n_toys=10000)    
    print()

    print("Performing toy Monte Carlo study under H0 (true PbPb ratio = true pp ratio), pp reference fixed...")
    toy_mc_mean_pbpb_pp_fixed(pp_data, pbpb_data, "pp_fixed", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo study under H0 (true PbPb ratio = true pp ratio), both systems fluctuating...")
    toy_mc_mean_pbpb_both_fluctuate(pp_data, pbpb_data, "pp_also_fluctuating", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo study under H0 only with central pbpb data (true PbPb ratio = true pp ratio), pp reference fixed...")
    toy_mc_mean_pbpb_pp_fixed(pp_data, pbpb_data_central, "pp_fixed_central", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo study under H0 only with central pbpb data (true PbPb ratio = true pp ratio), both systems fluctuating...")
    toy_mc_mean_pbpb_both_fluctuate(pp_data, pbpb_data_central, "pp_also_fluctuating_central", n_toys=10000000000)
    print()

    # print("Performing toy Monte Carlo study under H0 only with central pbpb data (true PbPb ratio = true pp ratio), both systems fluctuating...")
    # toy_mc_mean_pbpb_both_fluctuate_rho_confidence_intervals(pp_data, pbpb_data_central, "pp_also_fluctuating_central", n_rho_samples=10000)
    # print()

    print("Analytic significance of the pol0 difference, scanning the rho's (all PbPb data)...")
    analytic_significance_rho_confidence_intervals(pp_data, pbpb_data, "pp_also_fluctuating")
    print()

    print("Analytic significance of the pol0 difference, scanning the rho's (central PbPb data)...")
    analytic_significance_rho_confidence_intervals(pp_data, pbpb_data_central, "pp_also_fluctuating_central")
    print()

    print("Performing toy Monte Carlo for Kendall's tau")
    toy_mc_kendall_tau(pp_data, pbpb_data, "kendalls", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Kendall's tau")
    toy_mc_kendall_tau_oo(pp_data, pbpb_data, oo_data, "kendalls_oo", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Kendall's tau (pp only)")
    toy_mc_kendall_single_system(pp_data, "kendalls_pp_only", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Kendall's tau (PbPb only)")
    toy_mc_kendall_single_system(pbpb_data, "kendalls_pbpb_only", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Kendall's tau (OO only)")
    toy_mc_kendall_single_system(oo_data, "kendalls_oo_only", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Spearman's coefficient")
    toy_mc_spearman_tau_oo(pp_data, pbpb_data, oo_data, "spearman_oo", n_toys=10000000000)
    print()

    print("Performing toy Monte Carlo for Theil-Sen slope")
    toy_mc_theil_sen_slope_oo(pp_data, pbpb_data, oo_data, "theil_sen_slope_oo", n_toys=10000000000)
    print()


