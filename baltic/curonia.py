"""This module provides tools for creating composite plots that combine ``baltic`` trees with other
derived data visualisations.

**Notes**

This version of ``baltic`` (v1.0 (Cedar)) contains many API changes from previous versions, and is not backwards-compatible. If you find pieces of documentation that refer to the old API, please let us know and we will try to update them with the next update.


**Attributes**

logger : ``logging.Logger``
    Default logger which will be passed to other ``baltic`` functions.
"""
import logging
import warnings
import os
from collections import Counter
import numpy as np
import matplotlib as mpl
from scipy.interpolate import interp1d
from scipy.optimize import minimize
from baltic.bt_utils import calendar_to_decimal_date, desaturate_cmap, _import_optional
from baltic import Reticulation

logger = logging.getLogger("baltic.curonia")

def indexObs(node, count = 0):
    """
    Traverse tree structure, assign an index to every observation.

    **Parameters**

    node : :class:`baltic.branchLike.BranchLike`
        Branch whose descendant observations will be indexed.

    count : int, default=0
        Starting index value.

    **Returns**

    int
        Number of observations falling at or before each pivot.

    **Examples**

    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="divergence")
    >>> for branch in ll.Objects:
    ...     branch.traits["tps"] = np.array([branch.height])
    >>> _ = curonia.indexObs(ll.root)
    >>> ll.root.traits["leafs"].tolist()
    [0]
    """
    # node.traits['tps']=[bt.decimalDate(meta[strain]['date']) for strain in node['strains']]
    descendants = len(node.traits['tps'])

    node.traits['leafs'] = np.array(range(count, count + descendants), dtype = np.int_)

    count += descendants

    if node.is_node():
        for child in node.children:
            count = indexObs(child, count)

    return count


def propagateParentObs(node, traitName):
    """
    Propagate observations to parent node from unique counts of each branch.

    **Parameters**

    node : :class:`baltic.branchLike.BranchLike`
        Branch whose descendants contribute observations.

    traitName : str
        Trait key containing the observation arrays to merge.

    **Returns**

    object
        The trait value now stored on *node*, having been inherited from the
        nearest ancestor that carried one.

    **Examples**

    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="divergence")
    >>> _ = ll.traverse_tree()
    >>> for branch in ll.Objects:
    ...     branch.traits["samples"] = np.array([], dtype=int)
    >>> ll.get_leaf("A").traits["samples"] = np.array([1, 2])
    >>> ll.get_leaf("B").traits["samples"] = np.array([3])
    >>> ll.get_leaf("C").traits["samples"] = np.array([4])
    >>> merged = curonia.propagateParentObs(ll.root, "samples")
    >>> sorted(merged.tolist())
    [1, 2, 3, 4]
    """
    if node.is_node():
        for child in node.children:
            node.traits[traitName] = np.hstack((node.traits[traitName], propagateParentObs(child, traitName)))

    return node.traits[traitName]


def make_pivots(pivots, tps):
    """
    Construct pivot locations spanning the observation range.

    These pivots are consumed by :func:`count_observations` and
    :class:`frequency_estimator`.

    **Parameters**

    pivots : scalar or iterable
        Either the number of pivots to generate or explicit pivot values.
    tps : np.array
        Observation time points used to determine the span when ``pivots`` is a
        scalar.

    **Returns**

    pivots : np.array
        Array of pivot values.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.make_pivots(3, np.array([1.0, 2.0, 3.0])).shape
    (3,)
    >>> curonia.make_pivots([0.0, 0.5, 1.0], [0.2, 0.8]).tolist()
    [0.0, 0.5, 1.0]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    if np.isscalar(pivots):
        tps = np.asarray(tps)
        if tps.size < 2:
            raise ValueError("tps must contain at least two time points to construct pivots.")  # CHANGED: guard
        dt = np.max(tps) - np.min(tps)
        return np.linspace(np.min(tps) - 0.01 * dt, np.max(tps) + 0.01 * dt, int(pivots))
    else:
        pivots = np.asarray(pivots)
        if pivots.size < 2:
            raise ValueError("Need at least two pivot points.")  # CHANGED: guard
        return pivots


def count_observations(pivots, tps):
    """
    Count how many individual observations fall into the bin around each pivot.

    Bins are centred on each pivot and extend half a pivot spacing on either side, so
    an observation is counted towards the pivot it is closest to.

    **Parameters**

    pivots : scalar or iterable
        Pivot specification passed to :func:`make_pivots`.

    tps : sequence[float]
        Observation time points to bin.

    **Returns**

    numpy.ndarray
        Integer counts, one per pivot.

    **Examples**

    >>> import numpy as np
    >>> from baltic import curonia
    >>> counts = curonia.count_observations(np.array([0.0, 1.0, 2.0]), [0.1, 0.9, 1.2])
    >>> counts.tolist()
    [1, 2, 0]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    pivots = make_pivots(pivots, tps)
    dt = pivots[1] - pivots[0]
    # bins are centered on pivots, each bin spanning +/- 0.5*dt around each pivot
    counts, _ = np.histogram(tps, bins=[pivots[0] - 0.5 * dt] + list(pivots + 0.5 * dt))
    return counts


def running_average(obs, ws):
    """
    Calculate a running average over a sequence of observations.

    This smoother is used by :meth:`frequency_estimator.initial_guess`.

    **Parameters**

    obs : list/np.array(bool)
        Observations to smooth.
    ws : int
        Window size measured in number of consecutive points.

    **Returns**

    np.array(float)
        Running average of the observations.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.running_average([0, 1, 1, 0], 2).round(2).tolist()
    [0.0, 0.5, 1.0, 0.5]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    ws = int(ws)
    try:
        tmp_vals = np.convolve(np.ones(ws, dtype=float) / ws, obs, mode='same')
        # fix the edges. using mode='same' assumes zeros outside the range
        if ws % 2 == 0:
            tmp_vals[:ws // 2] *= float(ws) / np.arange(ws // 2, ws)
            if ws // 2 > 1:
                tmp_vals[-ws // 2 + 1:] *= float(ws) / np.arange(ws - 1, ws // 2, -1.0)
        else:
            tmp_vals[:ws // 2] *= float(ws) / np.arange(ws // 2 + 1, ws)
            tmp_vals[-ws // 2:] *= float(ws) / np.arange(ws, ws // 2, -1.0)
    except Exception:
        tmp_vals = 0.5 * np.ones_like(obs, dtype=float)
    return tmp_vals


def fix_freq(freq, pc):
    '''
    restricts frequencies to the interval [pc, 1-pc]
    removes np.nan values and avoids taking logarithms of 0 or divisions by 0

    This clipping is used by :func:`logit_transform` and :func:`logit_inv`.

    **Parameters**

    freq : array-like
        Frequencies to clip.

    pc : float
        Lower and upper clipping bound.

    **Returns**

    numpy.ndarray
        Frequencies clipped into ``[pc, 1 - pc]``, so neither exactly 0 nor
        exactly 1. This keeps the logit transform finite.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.fix_freq([0.0, 0.5, 1.0], 0.1).tolist()
    [0.1, 0.5, 0.9]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    '''
    freq = np.asarray(freq)
    freq = freq.copy()
    freq[np.isnan(freq)] = pc
    return np.minimum(1 - pc, np.maximum(pc, freq))


def logit_transform(freq, pc):
    """
    Transform frequencies to logit space after pseudocount clipping.

    The inverse transform is :func:`logit_inv`.

    **Parameters**

    freq : array-like
        Frequencies to transform.

    pc : float
        Pseudocount used to clip frequencies away from 0 and 1.

    **Returns**

    np.ndarray
        Logit-transformed frequencies.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.logit_transform([0.25, 0.75], 1e-4).round(3).tolist()
    [-1.099, 1.099]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    freq = np.asarray(freq)
    f = fix_freq(freq, pc)
    return np.log(f / (1 - f))


def logit_inv(logit_freq, pc):
    """
    Transform logit-space values back to clipped frequencies.

    This inverts :func:`logit_transform`.

    **Parameters**

    logit_freq : array-like
        Values in logit space.

    pc : float
        Pseudocount used to clip the reconstructed frequencies.

    **Returns**

    np.ndarray
        Frequencies constrained to the interval ``[pc, 1 - pc]``.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.logit_inv([-1.09861229, 1.09861229], 1e-4).round(2).tolist()
    [0.25, 0.75]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    logit_freq = np.asarray(logit_freq)
    tmp = np.exp(logit_freq)
    tmp = np.maximum(pc / (1 - pc), np.minimum((1 - pc) / pc, tmp))  # CHANGED: tighter symmetric clipping
    return tmp / (1.0 + tmp)


def pq(p):
    """
    Compute the Bernoulli variance term ``p * (1 - p)``.

    This quantity appears in :meth:`frequency_estimator.stiffLH`.

    **Parameters**

    p : array-like
        Frequencies or probabilities.

    **Returns**

    np.ndarray
        Elementwise Bernoulli variance term.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.pq([0.25, 0.5, 0.75]).tolist()
    [0.1875, 0.25, 0.1875]

    **Attribution**

    Adapted from the corresponding function or method in Nextstrain Augur's
    ``augur.frequency_estimators`` module, originally implemented by Richard
    Neher. Modified for use in ``baltic``.

    The upstream module is distributed under the GNU Affero General Public
    License, version 3 (AGPL-3.0). Augur's project copyright notice names
    Trevor Bedford and Richard Neher.

    Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
    License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
    """
    p = np.asarray(p)
    return p * (1 - p)


# ------------------------------------------------------------
# SINGLE-CLADE FREQUENCY ESTIMATOR
# ------------------------------------------------------------

class frequency_estimator(object):
    '''
    estimates a smooth frequency trajectory given a series of time stamped
    0/1 observations. The most likely set of frequencies at specified pivot values
    is determined by numerical minimization. Likelihood consists of a Bernoulli
    sampling term as well as a term penalizing rapid frequency shifts.
    '''

    def __init__(self, tps, obs, pivots,
                 stiffness=20.0, inertia=0.0,
                 tol=1e-3, pc=1e-4, ws=100, log_thres=10,
                 method='powell', **kwargs):
        """
        **Parameters**

        tps : list/np.array(float)
            array with numerical dates (one per sample)
        obs : list/np.array(bool)
            array with boolean observations (same length as tps)
        pivots : int/np.array(float)
            either integer specifying the number of pivot values,
            or list of explicit pivots
        stiffness : float, optional
            Smoothness penalty weight.
        inertia : float, optional
            Inertia penalty applied to frequency changes.
        tol : float, optional
            Optimizer tolerance.
        pc : float, optional
            Pseudocount used to clip frequencies.
        ws : int, optional
            Window size used for the initial running-average guess.
        log_thres : float, optional
            Threshold controlling log-space optimization behaviour.
        method : str, optional
            Optimization method passed to :func:`scipy.optimize.minimize`.
        \\*\\*kwargs : dict, optional
            Additional keyword arguments reserved for future optimizer options.

        **Returns**

        None
            The estimator is configured in place.

        **Examples**

        >>> from baltic.curonia import frequency_estimator
        >>> fe = frequency_estimator([0.0, 1.0, 2.0], [0, 1, 1], 3)
        >>> fe.pivots.shape
        (3,)

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        tmp_obs = np.array(sorted(zip(tps, obs), key=lambda x: x[0]))
        self.tps = tmp_obs[:, 0]
        self.obs = np.array(tmp_obs[:, 1], dtype=bool)
        self.stiffness = stiffness

        self.inertia = inertia
        self.interpolation_type = 'linear'
        self.tol = tol
        self.reg = 1e-6
        self.pc = pc
        self.ws = ws
        self.log_thres = log_thres
        self.method = method

        self.pivots = make_pivots(pivots, self.tps)

        good_tps = (self.tps >= self.pivots[0]) & (self.tps < self.pivots[-1])
        self.tps = self.tps[good_tps]
        self.obs = self.obs[good_tps]

    def initial_guess(self, pc=0.01):
        """
        Construct an initial frequency trajectory estimate on the pivot grid.

        This initializer is typically followed by :meth:`frequency_estimator.learn`.

        **Parameters**

        pc : float, optional
            Pseudocount used to clip the initial estimate away from 0 and 1.

        **Returns**

        np.ndarray
            Initial frequency values at each pivot.

        **Examples**

        >>> from baltic.curonia import frequency_estimator
        >>> fe = frequency_estimator([0.0, 1.0, 2.0], [0, 1, 1], 3)
        >>> guess = fe.initial_guess()
        >>> guess.shape
        (3,)

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        # generate a useful initial guess from a running average of the counts
        if self.tps.size == 0:
            # CHANGED: guard against empty tps
            return np.full_like(self.pivots, 0.5, dtype=float)

        if self.ws < len(self.obs):
            tmp_vals = running_average(self.obs, self.ws)
        else:
            tmp_vals = running_average(self.obs, len(self.obs))

        tmp_interpolator = interp1d(self.tps, tmp_vals, bounds_error=False, fill_value=-1)
        pivot_freq = tmp_interpolator(self.pivots)
        pivot_freq[self.pivots <= tmp_interpolator.x[0]] = tmp_vals[0]
        pivot_freq[self.pivots >= tmp_interpolator.x[-1]] = tmp_vals[-1]
        pivot_freq = fix_freq(pivot_freq, pc)
        return pivot_freq

    def stiffLH(self):
        """
        Compute the smoothness penalty term of the trajectory likelihood.

        This penalty is evaluated during :meth:`frequency_estimator.learn`.

        **Returns**

        float
            Log-likelihood contribution from the diffusion-style smoothness
            prior.

        **Examples**

        >>> from baltic.curonia import frequency_estimator
        >>> fe = frequency_estimator([0.0, 1.0, 2.0], [0, 1, 1], 3)
        >>> fe.dt = np.diff(fe.pivots)
        >>> fe.pivot_freq = fe.initial_guess()
        >>> isinstance(fe.stiffLH(), float)
        True

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        freq = self.pivot_freq
        dfreq = np.diff(freq)
        dfreq_penalty = dfreq[1:] - self.inertia * dfreq[:-1]
        pq_dt_freq = self.dt * pq(freq[:-1])

        # return wright-fisher diffusion likelihood for frequency change.
        return -0.25 * self.stiffness * (
            np.sum(dfreq_penalty ** 2 / pq_dt_freq[1:]) + dfreq[0] ** 2 / pq_dt_freq[0]
        )

    def learn(self, initial_guess=None):
        """
        Fit the frequency trajectory by numerical optimization.

        This method refines the trajectory initialized by
        :meth:`frequency_estimator.initial_guess`.

        **Parameters**

        initial_guess : callable, optional
            Function that accepts the pivot grid and returns an initial
            frequency trajectory.

        **Returns**

        None
            The fitted trajectory is stored on the estimator as ``pivot_freq``.

        **Examples**

        >>> from baltic.curonia import frequency_estimator
        >>> fe = frequency_estimator([0.0, 1.0, 2.0, 3.0], [0, 1, 1, 0], 4)
        >>> fe.learn()
        >>> fe.pivot_freq.shape
        (4,)

        **Attribution**

        Adapted from Nextstrain Augur's
        ``augur.frequency_estimators.frequency_estimator.learn``, originally
        implemented by Richard Neher. This includes the nested ``logLH``
        function, an interpolation compatibility fallback contributed by Sidney
        Bell, and an optimizer retry guard contributed by John Huddleston.
        Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        self.dt = np.diff(self.pivots)

        def logLH(x):
            # x is logit frequency
            self.pivot_freq = logit_inv(x, self.pc)
            try:
                freq = interp1d(self.pivots, x, kind=self.interpolation_type,
                                bounds_error=False, assume_sorted=True)
            except Exception:
                freq = interp1d(self.pivots, x, kind=self.interpolation_type,
                                bounds_error=False)
            estfreq = freq(self.tps)
            # Bernoulli log-likelihood over samples: obs*x - log(1+e^x)
            bernoulli_LH = np.sum(estfreq[self.obs]) - np.sum(np.log(1 + np.exp(estfreq)))

            stiffness_LH = self.stiffLH()
            LH = stiffness_LH + bernoulli_LH
            # penalize extreme logits beyond log_thres
            return -LH + np.sum((np.abs(x) > self.log_thres) * x ** 2)

        if initial_guess is None:
            initial_freq = self.initial_guess(pc=0.01)
        else:
            initial_freq = initial_guess(self.pivots)

        self.frequency_estimate = interp1d(self.pivots, initial_freq,
                                           kind=self.interpolation_type,
                                           bounds_error=False)
        self.pivot_freq = self.frequency_estimate(self.pivots)

        self.sol = minimize(logLH, logit_transform(self.pivot_freq, pc=self.pc),
                            method=self.method)
        if self.sol['success']:
            self.pivot_freq = logit_inv(self.sol['x'], self.pc)
        else:
            if self.method != "powell":
                logger.warning(f"Optimization with method {self.method!r} failed; retrying with 'powell'.")
                self.sol = minimize(logLH, logit_transform(self.pivot_freq, self.pc),
                                    method='powell')
            self.pivot_freq = logit_inv(self.sol['x'], self.pc)

        self.pivot_freq = fix_freq(self.pivot_freq, self.pc)
        self.frequency_estimate = interp1d(self.pivots, self.pivot_freq,
                                           kind=self.interpolation_type,
                                           bounds_error=False)

        logger.debug(f"neg logLH using {len(self.pivots)} pivots: {self.sol['fun']}")


class freq_est_clipped(object):
    """
    Wrapper for frequency_estimator that restricts estimation to a sensible
    time window around observations to avoid optimizing where there is no data.
    """

    def __init__(self, tps, obs, pivots, name=None, dtps=None, **kwargs):
        """
        Initialize a clipped frequency estimator around the observation window.

        **Parameters**

        tps : array-like
            Observation times.

        obs : array-like
            Boolean observations aligned with *tps*.

        pivots : np.ndarray
            Pivot grid on which frequencies will be estimated.

        name : str, optional
            Label used in diagnostic messages.

        dtps : float, optional
            Additional margin around the first and last positive observation.

        \\*\\*kwargs : dict, optional
            Additional keyword arguments forwarded to
            :class:`frequency_estimator`.

        **Returns**

        None
            The estimator is configured in place.

        **Examples**

        >>> from baltic.curonia import freq_est_clipped
        >>> fe = freq_est_clipped([0.0, 1.0, 2.0], [0, 1, 1], np.array([0.0, 1.0, 2.0]), name="demo")
        >>> fe.valid
        True

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        super(freq_est_clipped, self).__init__()
        tmp_obs = np.array(sorted(zip(tps, obs), key=lambda x: x[0]))
        self.tps = tmp_obs[:, 0]
        self.obs = np.array(tmp_obs[:, 1], dtype=bool)
        self.pivots = pivots
        self.name = name

        # pivot spacing
        pivot_dt = self.pivots[1] - self.pivots[0]
        if dtps is None:
            self.dtps = 2.0 * pivot_dt
        else:
            self.dtps = max(dtps, pivot_dt)

        # CHANGED: simple, robust window based on first/last positive obs
        pos_idx = np.where(self.obs)[0]
        if pos_idx.size == 0:
            logger.warning(f"[{self.name}] no positive observations; estimator marked invalid.")
            self.valid = False
            return

        first_t = self.tps[pos_idx[0]]
        last_t = self.tps[pos_idx[-1]]

        tps_lower_cutoff = max(self.pivots[0], first_t - self.dtps)
        tps_upper_cutoff = min(self.pivots[-1], last_t + self.dtps)

        self.good_tps = (self.tps >= tps_lower_cutoff) & (self.tps <= tps_upper_cutoff)
        self.valid = True
        if self.good_tps.sum() < 3:
            logger.warning(f"[{self.name}] too few valid time points ({self.good_tps.sum()}); estimator marked invalid.")
            self.valid = False
            return

        reduced_obs = self.obs[self.good_tps]
        reduced_tps = self.tps[self.good_tps]

        self.pivot_lower_cutoff = min(reduced_tps[0], tps_lower_cutoff) - pivot_dt
        self.pivot_upper_cutoff = max(reduced_tps[-1], tps_upper_cutoff) + pivot_dt

        self.good_pivots = (self.pivots >= self.pivot_lower_cutoff) & \
                           (self.pivots <= self.pivot_upper_cutoff)

        if self.good_pivots.sum() < 2:
            # expand window slightly if needed
            self.good_pivots = self.good_pivots | np.roll(self.good_pivots, 1) | np.roll(self.good_pivots, -1)

        self.fe = frequency_estimator(reduced_tps, reduced_obs,
                                      self.pivots[self.good_pivots], **kwargs)

    def learn(self):
        """
        Fit the clipped frequency estimator and expand the result to the full pivot grid.

        This wraps :meth:`frequency_estimator.learn` on a reduced pivot window.

        **Returns**

        None
            The fitted trajectory is stored as ``pivot_freq`` on the full pivot grid.
            When the estimator is not ``valid`` -- too few observations to define a
            window -- it returns early with ``pivot_freq`` set to all zeros rather
            than fitting anything.

        **Examples**

        >>> from baltic.curonia import freq_est_clipped
        >>> fe = freq_est_clipped([0.0, 1.0, 2.0, 3.0], [0, 1, 1, 0], np.array([0.0, 1.0, 2.0, 3.0]), name="demo")
        >>> fe.learn()
        >>> fe.pivot_freq.shape
        (4,)

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        if not self.valid:
            self.pivot_freq = np.zeros_like(self.pivots)
            return

        self.fe.learn()

        self.pivot_freq = np.zeros_like(self.pivots)
        self.pivot_freq[self.good_pivots] = self.fe.pivot_freq

        # CHANGED: no forced 0/1 outside window — let higher-level logic decide
        # Previously there was special-case clamping by lineage name.


class nested_frequencies(object):
    """
    estimates frequencies of mutually exclusive events such as mutations
    at a particular genomic position or subclades in a tree
    """

    def __init__(self, tps, obs, pivots, **kwargs):
        """
        Initialize a nested collection of :class:`freq_est_clipped` estimators.

        **Parameters**

        tps : np.array
            array of numerical dates (one per sample in this parent node)
        obs : dict[str, np.array(bool)]
            mapping: key -> boolean array (same length as tps)
        pivots : np.array
            pivot values
        \\*\\*kwargs : dict, optional
            Additional keyword arguments forwarded to nested frequency
            estimators.

        **Returns**

        None
            The estimator is configured in place.

        **Examples**

        >>> from baltic.curonia import nested_frequencies
        >>> nf = nested_frequencies(
        ...     np.array([0.0, 1.0, 2.0]),
        ...     {"A": np.array([True, False, False]), "B": np.array([False, True, True])},
        ...     np.array([0.0, 1.0, 2.0]),
        ... )
        >>> sorted(nf.obs)
        ['A', 'B']

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        super(nested_frequencies, self).__init__()
        self.tps = np.asarray(tps)
        self.obs = obs
        self.pivots = np.asarray(pivots)
        self.kwargs = kwargs

    def calc_freqs(self):
        """
        Estimate mutually exclusive child frequencies on a shared pivot grid.

        Each child trajectory is estimated with :class:`freq_est_clipped`.

        **Returns**

        dict
            Mapping of observation key to estimated pivot frequencies.

        **Examples**

        >>> from baltic.curonia import nested_frequencies
        >>> nf = nested_frequencies(
        ...     np.array([0.0, 1.0, 2.0, 3.0]),
        ...     {"A": np.array([True, True, False, False]), "B": np.array([False, False, True, True])},
        ...     np.array([0.0, 1.0, 2.0, 3.0]),
        ... )
        >>> freqs = nf.calc_freqs()
        >>> sorted(freqs)
        ['A', 'B']

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        # sort by total number of positives per clade (largest first)
        sorted_obs = sorted(self.obs.items(), key=lambda x: x[1].sum(), reverse=True)

        self.remaining_freq = np.ones_like(self.pivots)
        self.frequencies = {}

        # CHANGED: no valid_tps shrinking; use the full tps for all clades
        # This keeps observations aligned and avoids subtle mask bugs.
        for mut, obs in sorted_obs:
            fe = freq_est_clipped(self.tps, obs, self.pivots, name=mut, **self.kwargs)

            if not getattr(fe, "valid", False):
                # no usable data for this clade
                self.frequencies[mut] = np.zeros_like(self.remaining_freq)
                continue

            fe.learn()
            self.frequencies[mut] = self.remaining_freq * fe.pivot_freq
            self.remaining_freq *= (1.0 - fe.pivot_freq)

        return self.frequencies


class tree_frequencies(object):
    """
    Frequency estimator on an abstract lineage tree.

    **Notes**

    - There is a SINGLE global list of observation times stored at the root:
      ``tree.root.traits['tps']`` -> ``np.array`` of shape ``(N,)``
      where N is the number of sequences.
    - Each node (internal or leaf) has:
      ``node.traits['leafs']`` -> ``np.array`` of integer indices into
      ``root.traits['tps']``
      corresponding to all samples descended from that lineage.
    - The tree itself is small (lineage-level), but N can be large.
    """

    def __init__(self, tree, timepoints, pc=1e-4, **kwargs):
        """
        Initialize a tree-wide clade frequency estimator.

        **Parameters**

        tree : :class:`baltic.tree.Tree`
            Tree whose nodes carry observation metadata.

        timepoints : int or array-like
            Number of pivots or explicit pivot locations used for frequency
            estimation.

        pc : float, optional
            Pseudocount used to clip frequencies away from 0 and 1.

        \\*\\*kwargs : dict, optional
            Additional keyword arguments forwarded to nested estimators.

        **Returns**

        None
            The estimator is configured in place; :meth:`prepare` is called before
            it returns.

        **Examples**

        >>> import baltic as bt
        >>> from baltic.curonia import tree_frequencies
        >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="time")
        >>> _ = ll.traverse_tree()
        >>> ll.set_absolute_time(2020.0)
        >>> for branch in ll.Objects:
        ...     branch.traits["tps"] = np.array([branch.absoluteTime])
        >>> tf = tree_frequencies(ll, 4)
        >>> tf.pivots.shape
        (4,)

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """

        self.tree = tree
        self.timepoints = timepoints
        self.kwargs = kwargs
        self.pc = pc

        self.prepare()

    def prepare(self):
        """
        Prepare:
            - grab global tps from root
            - initialize root frequency trajectory
            - precompute counts per pivot

        This is the setup stage for :meth:`tree_frequencies.estimate_clade_frequencies`.

        **Returns**

        None
            Pivots, the root trajectory and per-pivot counts are stored on the
            estimator. Called automatically by ``__init__``.

        **Examples**

        >>> import baltic as bt
        >>> from baltic.curonia import tree_frequencies
        >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="time")
        >>> _ = ll.traverse_tree()
        >>> ll.set_absolute_time(2020.0)
        >>> for branch in ll.Objects:
        ...     branch.traits["tps"] = np.array([branch.absoluteTime])
        >>> tf = tree_frequencies(ll, 4)
        >>> tf.counts.shape
        (4,)

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        # CHANGED: operate on abstract lineage tree with global tps
        indexObs(self.tree.root) ## assign indices to observations

        propagateParentObs(self.tree.root, 'tps') ## propagate observation dates to parents
        propagateParentObs(self.tree.root, 'leafs') ## propagate observation indices to parents

        minT, maxT = min(self.tree.root.traits['tps']), max(self.tree.root.traits['tps'])
        self.pivots = np.linspace(minT, maxT, self.timepoints)

        try:
            self.tps = np.asarray(self.tree.root.traits['tps'])
        except KeyError:
            raise KeyError("Expected tree.root.traits['tps'] with global observation times.")

        if np.isscalar(self.pivots):
            self.frequencies = {self.tree.root.index: np.ones(int(self.pivots))}
        else:
            self.pivots = np.asarray(self.pivots)
            self.frequencies = {self.tree.root.index: np.ones_like(self.pivots)}

        self.counts = count_observations(self.pivots, self.tps)





    def estimate_clade_frequencies(self):
        """
        Compute frequencies for all clades in a top-down manner.

        For each internal node:
          - restrict to its descendant sample indices
          - build a per-child boolean obs array w.r.t. those indices
          - run :class:`nested_frequencies`

        **Returns**

        dict
            Mapping from node index to that clade's frequency trajectory, also
            stored on the estimator as ``frequencies``.

        **Examples**

        >>> import baltic as bt
        >>> from baltic.curonia import tree_frequencies
        >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="time")
        >>> _ = ll.traverse_tree()
        >>> ll.set_absolute_time(2020.0)
        >>> for branch in ll.Objects:
        ...     branch.traits["tps"] = np.array([branch.absoluteTime])
        >>> tf = tree_frequencies(ll, 4)
        >>> freqs = tf.estimate_clade_frequencies()
        >>> ll.root.index in freqs
        True

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """

        # internal nodes in pre-order (root first)
        internal_nodes = self.tree.traverse_tree(includeCondition=lambda k: k.is_node())

        for node in internal_nodes:
            if not hasattr(node, 'traits') or 'leafs' not in node.traits:
                continue  # nothing to do

            node_indices = np.asarray(node.traits['leafs'], dtype=int)
            if node_indices.size == 0:
                continue

            node_tps = self.tps[node_indices]

            # build observation dict over children
            obs_to_estimate = {}
            for child in node.children:
                if 'leafs' not in child.traits:
                    continue
                child_indices = np.asarray(child.traits['leafs'], dtype=int)
                if child_indices.size == 0:
                    continue

                # Boolean array per sample in this node: True if sample in this child
                obs = np.isin(node_indices, child_indices)
                if obs.sum() == 0:
                    continue
                obs_to_estimate[child.index] = obs

            if not obs_to_estimate:
                continue

            logger.debug(f"Estimating nested frequencies for node {node.index} "
                         f"with {len(obs_to_estimate)} children.")

            ne = nested_frequencies(node_tps, obs_to_estimate, self.pivots,
                                    pc=self.pc, **self.kwargs)
            child_freqs = ne.calc_freqs()

            parent_key = node.index
            if parent_key not in self.frequencies:
                # e.g. root: ensure it has a trajectory (should have from prepare)
                self.frequencies[parent_key] = np.ones_like(self.pivots)

            for clade_key, cfreq in child_freqs.items():
                self.frequencies[clade_key] = self.frequencies[parent_key] * cfreq

        # Assign zero frequencies to tips that did not pass the node_filter.
        # for tip in self.tree.get_external():
        #     if not self.node_filter(tip):
        #         self.frequencies[tip.index] = np.zeros(len(self.pivots))

        return self.frequencies

    def calc_confidence(self):
        """
        Approximate confidence using Bernoulli sampling variance.

        This operates on trajectories produced by
        :meth:`tree_frequencies.estimate_clade_frequencies`.

        **Returns**

        dict
            Mapping from node index to per-pivot confidence values, also stored on
            the estimator as ``confidence``.

        **Notes**

        This is a Bernoulli sampling-variance approximation, not a posterior
        interval: it reflects how many observations underlie each pivot, and takes
        no account of the smoothing prior used during fitting.

        **Examples**

        >>> import baltic as bt
        >>> from baltic.curonia import tree_frequencies
        >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="time")
        >>> _ = ll.traverse_tree()
        >>> ll.set_absolute_time(2020.0)
        >>> for branch in ll.Objects:
        ...     branch.traits["tps"] = np.array([branch.absoluteTime])
        >>> tf = tree_frequencies(ll, 4)
        >>> _ = tf.estimate_clade_frequencies()
        >>> confidence = tf.calc_confidence()
        >>> ll.root.index in confidence
        True

        **Attribution**

        Adapted from the corresponding function or method in Nextstrain Augur's
        ``augur.frequency_estimators`` module, originally implemented by Richard
        Neher. Modified for use in ``baltic``.

        The upstream module is distributed under the GNU Affero General Public
        License, version 3 (AGPL-3.0). Augur's project copyright notice names
        Trevor Bedford and Richard Neher.

        Source: https://github.com/nextstrain/augur/blob/master/augur/frequency_estimators.py
        License: https://github.com/nextstrain/augur/blob/master/LICENSE.txt
        """
        self.confidence = {}
        for key, freq in self.frequencies.items():
            freq = np.asarray(freq)

            self.confidence[key] = np.sqrt(
                (1.0 / (1 + self.counts) + freq * (1 - freq)) /
                (1.0 + self.counts)
            )
        return self.confidence


def clip_freq(ys,threshold=0.00):
    """
    Return the timeline indices spanning the part of a frequency trajectory that is at or above ``threshold``.

    The returned indices run from one position *before* the first value at or above
    ``threshold`` (so that a polygon drawn from them starts at zero) through the last
    value at or above ``threshold``. No leading index is added when the trajectory already
    starts above ``threshold``, and no trailing index is added. An empty list is returned
    if the trajectory sums to zero or never reaches ``threshold``.

    This is used by :func:`plot_Muller` when trimming lineage polygons.

    **Parameters**

    ys : sequence[float]
        Frequency trajectory to trim.

    threshold : float, default=0.0
        Minimum frequency required for a time point to count as present. With the
        default of ``0.0`` every index is returned unless the trajectory sums to zero.

    **Returns**

    list[int]
        Indices into ``ys`` to keep.

    **Examples**

    >>> from baltic import curonia
    >>> curonia.clip_freq([0.0, 0.2, 0.5, 0.0], threshold=0.1)
    [0, 1, 2]
    >>> curonia.clip_freq([0.2, 0.5, 0.0, 0.0], threshold=0.1)
    [0, 1]
    >>> curonia.clip_freq([0.0, 0.0], threshold=0.1)
    []
    """
    if sum(ys) == 0.0:
        return []

    xs = range(len(ys))

    # Find first pivot above threshold
    start = next((i for i, y in enumerate(ys) if y >= threshold), None)

    # Find last pivot above threshold
    end_rev = next((i for i, y in enumerate(ys[::-1]) if y >= threshold), None)

    if start is None:
        return []  # nothing above threshold at all

    if end_rev is None:
        # No trailing value above threshold — only leading ones
        end = start
    else:
        end = len(ys) - end_rev - 1  # convert reverse index to forward index

    # ensure at least one pivot
    if start > end:
        end = start

    # avoid slicing at 0-index bug
    if start == 0:
        start = 1

    return list(xs)[start-1:end+1]


def plot_Muller(ax, node, timeline, frequenciesDict, bottom = None, colourFxn = None, outlineColourFxn = None,
    labelFxn = None, Muller = True, normaliseFreqFxn = None, orientation = 'horizontal',
    filterFxn = None, clipThreshold = 0.001, level = None, **kwargs):
    """
    Plot a Muller-style stacked frequency area for a node and its descendants.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which the frequency polygon should be drawn.

    node : :class:`baltic.branchLike.BranchLike`
        Root branch of the clade or lineage to plot.

    timeline : sequence
        Ordered x- or y-axis positions corresponding to the sampled frequency
        values in ``frequenciesDict``.

    frequenciesDict : dict
        Mapping from branch index to a sequence of frequencies defined on
        ``timeline``.

    bottom : sequence, optional
        Baseline coordinates for the current lineage. If omitted, the lineage is
        centred on zero before descendants are stacked into it.

    colourFxn : callable, optional
        Function mapping a branch to its fill colour.

    outlineColourFxn : callable, optional
        Function mapping a branch to its outline colour.

    labelFxn : callable, optional
        Function returning the legend label for each plotted branch.

    Muller : bool, default=True
        If ``True``, add padding between descendant lineages so they render as a
        Muller plot. If ``False``, descendants are stacked without that extra
        spacing.

    normaliseFreqFxn : callable, optional
        Function applied to each lineage frequency vector before plotting.

    orientation : {'horizontal', 'vertical'}, default="horizontal"
        Direction in which the timeline should be plotted.

    filterFxn : callable, optional
        Predicate used to decide whether a branch should be drawn.

    clipThreshold : float, default=0.001
        Minimum frequency used when trimming leading and trailing zero-like
        regions from a lineage.

    level : int, optional
        Z-order level used for the current branch and incremented recursively
        for descendants.

    \\*\\*kwargs : dict, optional
        Additional keyword arguments forwarded to
        :meth:`matplotlib.axes.Axes.fill_between` or
        :meth:`matplotlib.axes.Axes.fill_betweenx`.

    **Returns**

    list[float]
        Updated baseline values after adding the current node's frequency
        profile.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.0);", treeType="divergence")
    >>> _ = ll.traverse_tree()
    >>> root = ll.root
    >>> internal = ll.find_MRCA("A", "B")
    >>> timeline = [0, 1, 2]
    >>> frequencies = {
    ...     root.index: [0.6, 0.7, 0.5],
    ...     internal.index: [0.3, 0.4, 0.2],
    ...     ll.get_leaf("A").index: [0.1, 0.2, 0.1],
    ...     ll.get_leaf("B").index: [0.1, 0.1, 0.05],
    ...     ll.get_leaf("C").index: [0.2, 0.2, 0.25],
    ... }
    >>> fig, ax = plt.subplots()
    >>> top = curonia.plot_Muller(ax, root, timeline, frequencies, colourFxn=lambda k: "steelblue")
    >>> len(top)
    3
    """
    from collections import Counter

    valid_orientations = ['vertical', 'horizontal']
    assert orientation in valid_orientations, f"Orientation '{orientation}' not recognised. Must be one of {', '.join(valid_orientations)}."

    if level is None: level=1
    if filterFxn is None: filterFxn=lambda n: True

    if colourFxn is None: colourFxn = lambda k: 'lightgray'
    if outlineColourFxn is None: outlineColourFxn = lambda k: 'white'

    localKwargs = dict(kwargs)

    if 'facecolor' in localKwargs or 'fc' in localKwargs:
        warnings.warn("facecolor/fc provided in kwargs will be ignored. Muller plot colours are controlled via colourFxn.")
    if 'edgecolor' in localKwargs or 'ec' in localKwargs:
        warnings.warn("edgecolor/ec provided in kwargs will be ignored. Muller plot outlines are controlled via outlineColourFxn.")
    if 'zorder' in localKwargs:
        warnings.warn("zorder provided in kwargs will be ignored. Muller plot needs to use zorder to ensure descendant lineages are displayed on top.")

    ys=frequenciesDict[node.index] ## returns values of a node over time
    if normaliseFreqFxn: ## if normalise function available - normalise frequencies
        ys=normaliseFreqFxn(ys)

    bottom=[0-y/2 for y in ys] if bottom==None else bottom ## if no bottom provided - compute it

    xs=range(len(ys)) ## indices of frequencies
    xx=clip_freq(ys, clipThreshold) ## reindex frequencies to clip zeroes at the beginning and end

    localKwargs['fc'] = colourFxn(node)
    localKwargs['ec'] = outlineColourFxn(node)
    localKwargs['zorder'] = level
    if 'alpha' not in localKwargs: localKwargs['alpha'] = 1.0

    clipped_timeline = [timeline[t] for t in xx]
    clipped_bottom = [bottom[t] for t in xx]
    clipped_values = [bottom[t] + ys[t] for t in xx]

    label = labelFxn(node) if labelFxn else ''


    if orientation == 'horizontal':
        fillBetweenFxn = ax.fill_between
    elif orientation == 'vertical':
        fillBetweenFxn = ax.fill_betweenx

    if filterFxn(node):
        fillBetweenFxn(clipped_timeline, clipped_bottom, clipped_values, label = label, **localKwargs) ## plot frequency

    if node.is_node(): ## if node has children
        children = node.children ## children of node

        clipped_children = [list(clip_freq(frequenciesDict[ch.index], clipThreshold)) for ch in children] ## clip frequencies of child
        clipped_freqs = Counter(sum(clipped_children, [])) ## count how many timeline indices are left

        children_sum=[sum([frequenciesDict[ch.index][t] for ch in children]) for t in xs] ## total frequency of children

        if normaliseFreqFxn:
            children_sum = normaliseFreqFxn(children_sum) ## if normalise available - normalise child frequencies

        available_space = [(ys[t] - children_sum[t]) for t in xs] ## node frequency - all children frequencies = padding space left
        N_children = [clipped_freqs[t] + 1 if clipped_freqs[t] > 0 else 1 for t in xs] ## count+1 of indices = number of children at any point
        unique_space = [available_space[t] / N_children[t] for t in xs] ## how much padding to add

        temp_bottom = bottom ## start with bottom

        for c,child in enumerate(children): ## iterate over children

            child_freq = clip_freq(frequenciesDict[child.index], clipThreshold) ## clip child frequencies

            if Muller:
                padded_bottom = [temp_bottom[t] + unique_space[t] if t in child_freq else temp_bottom[t] for t in xs] ## pad bottom with space available, if a child is present
            else:
                padded_bottom = [temp_bottom[t] if t in child_freq else temp_bottom[t] for t in xs]


            temp_bottom = plot_Muller(ax = ax, node = child, timeline = timeline,
                               frequenciesDict = frequenciesDict, bottom = padded_bottom,
                               colourFxn = colourFxn, outlineColourFxn = outlineColourFxn,
                               labelFxn = labelFxn, Muller = Muller, normaliseFreqFxn = normaliseFreqFxn,
                               filterFxn = filterFxn, orientation = orientation, clipThreshold = clipThreshold, **kwargs) ## draw frequency for each child, padding as you go

    return [bottom[t] + ys[t] for t in xs] ## new bottom is bottom+this node's values


#### convex hulls around clades
#### matrix + tree
#### LBI
#### layering function for colouring (e.g. marking discovery paths)


def position_Bezier_control(pointA, pointB, height, frac):
    """
    Given a line defined by 2 points A & B,
    find a third point at a given distance (height) that defines a line perpendicular to line AB which intercepts AB at fraction (frac) along AB.
    Equation derived by Luiz Max Fagundes de Carvalho (University of Edinburgh).

    This geometry helper is used by :func:`plot_gradient_clade_tree`.

    **Parameters**

    pointA, pointB : tuple[float, float]
        Endpoints of the line segment.

    height : float
        Distance of the control point from the segment.

    frac : float
        Fractional position along the segment at which the perpendicular is
        constructed.

    **Returns**

    tuple[float, float]
        Coordinates of the control point (as numpy floats).

    **Examples**

    >>> from baltic import curonia
    >>> tuple(round(float(x), 2) for x in curonia.position_Bezier_control((0.0, 0.0), (2.0, 0.0), 1.0, 0.5))
    (1.0, 1.0)
    """
    x1, y1 = pointA
    x2, y2 = pointB

    sign = 1
    if x1 > x2:
        sign = -1

    slope = (y2 - y1) / (x2 - x1)
    d=np.sqrt((y2 - y1)**2 + (x2 - x1)**2) ## distance between points

    h=np.sqrt(height**2 + (d * frac)**2) ## distance between desired height and point along line

    n1 = x1 + h * np.cos(np.arctan(height / float(d) / frac) + np.arctan(slope)) * sign ## magic
    n2 = y1 + h * np.sin(np.arctan(height / float(d) / frac) + np.arctan(slope)) * sign

    return (n1, n2) ## return third point's coordinate
##########################


def plot_root_to_tip(ax, tree,
                     colour = None, colourFxn = None,
                     pointSize = None, pointSizeFxn = None,
                     outline = True, outlineColour = None, outlineColourFxn = None,
                     outlineSize = None, outlineSizeFxn = None,
                     orientation = 'horizontal',
                     targetFxn = None,
                     plotRegression = True, plotTree = False,
                     highlightOutliers = False, outlierThres = None, outlierColour = None,
                     pointKwargs = {}, lineKwargs = {}, treeKwargs = {}):
    """
    Plot a root-to-tip regression for a divergence tree with dated tips.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw the regression.
    tree : :class:`baltic.tree.Tree`
        Divergence tree whose tips have ``absoluteTime`` values.
    colour, colourFxn, pointSize, pointSizeFxn, outline, outlineColour, outlineColourFxn, outlineSize, outlineSizeFxn : optional
        Point styling controls passed through to the scatter layers.
    orientation : {"horizontal", "vertical"}, default="horizontal"
        Orientation of the plot.
    targetFxn : callable, optional
        Predicate selecting which tips to include in the regression.
    plotRegression : bool, default=True
        If ``True``, draw the fitted regression line.
    plotTree : bool, default=False
        If ``True``, overlay the tree projected into regression space.
    highlightOutliers : bool, default=False
        If ``True``, draw outlines for outlier tips in ``outlierColour``.
    outlierThres : float, optional
        Residual threshold used to classify outliers. If omitted, a default based on
        the residual standard deviation is used.
    outlierColour : matplotlib color, optional
        Outline colour for highlighted outliers.
    pointKwargs, lineKwargs, treeKwargs : dict, optional
        Additional keyword arguments forwarded to the point, regression-line, and
        tree plotting calls respectively.

    **Returns**

    tuple
        ``(outliers, slope, intercept, residuals)`` where ``outliers`` is the list
        of selected outlier tips and ``residuals`` is keyed by tip name.

    **Examples**

    >>> import io
    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> import contextlib
    >>> handle = io.StringIO("((A|2020-01-01:0.1,B|2020-06-01:0.2):0.3,C|2021-01-01:0.4);")
    >>> ll = bt.io.load_newick(handle, treeType="divergence", absoluteTime=True)
    >>> fig, ax = plt.subplots()
    >>> with contextlib.redirect_stdout(io.StringIO()):
    ...     result = curonia.plot_root_to_tip(ax, ll)
    >>> len(result)
    4
    """

    import math
    from baltic.bt_utils import desaturate_cmap, calendar_to_decimal_date, decimal_to_calendar_date
    from scipy.stats import linregress

    assert tree.treeType == 'divergence', f"Cannot run root-to-tip regression on a time tree. Branch lengths must be in substitution space."
    assert orientation in ['horizontal', 'vertical'], f"Orientation {orientation} not recognised. Must be 'horizontal' or 'vertical'."

    func_logger = logging.getLogger("baltic.bt_utils.plot_root_to_tip")
    func_logger.setLevel(logging.INFO)
    func_logger.propagate = False
    if not func_logger.handlers:
        import sys
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter("[root_to_tip] %(message)s"))
        handler.setLevel(logging.INFO)
        func_logger.addHandler(handler)

    if targetFxn is None: targetFxn = lambda k: k.is_leaf()

    localPointKwargs = dict(pointKwargs)
    localLineKwargs = dict(lineKwargs)
    localTreeKwargs = dict(treeKwargs)

    tipOrder = tree.get_external(targetFxn)

    ys = [k.height for k in tipOrder]
    xs = [k.absoluteTime for k in tipOrder if k.absoluteTime]

    assert len(xs) > 0, f"Tips do not have an assigned `absoluteTime` attribute that represents tip collection dates."
    assert len(xs) == len(ys), f"Some branches missing collection dates. Branhes with heights: {len(ys)}; with collection dates: {len(xs)}."
    #################

    # Colour logic
    if colour is not None and colourFxn is not None:
        raise ValueError(
            "Cannot specify both colour and colourFxn. Please use only one."
        ) ## should be a warning, since this eventuality is handled in the next line
    if colour is None and colourFxn is None:
        cmap = desaturate_cmap(mpl.cm.Spectral, 0.6)
        norm = mpl.colors.Normalize(min(xs), max(xs))
        colourFxn = lambda k: cmap(norm(k.absoluteTime))

    elif colourFxn is None:
        colourFxn = lambda k: colour

    if outlineColour is None and outlineColourFxn is None:
        outlineColourFxn = lambda k: "k"
    elif outlineColourFxn is None:
        outlineColourFxn = lambda k: outlineColour

    # Point size logic
    if pointSize is not None and pointSizeFxn is not None:
        raise ValueError(
            "Cannot specify both pointSize and pointSizeFxn. Please use only one."
        )
    if pointSize is None and pointSizeFxn is None:
        pointSizeFxn = lambda k: 60
    elif pointSizeFxn is None:
        pointSizeFxn = lambda k: pointSize

    # Outline size logic
    if outlineSize is not None and outlineSizeFxn is not None:
        raise ValueError(
            "Cannot specify both outlineSize and outlineSizeFxn. Please use only one."
        )
    if outlineSize is None and outlineSizeFxn is None:
        outlineSizeFxn = lambda k: ((2+math.sqrt(pointSizeFxn(k)/math.pi))**2)*math.pi
    elif outlineSizeFxn is None:
        outlineSizeFxn = lambda k: outlineSize

    slope, intercept, rval, _, std_err = linregress(xs, ys) ## run linear regression

    tmrca = -intercept / slope
    func_logger.info(f"Root-to-tip regression parameters: slope = {slope:.4e} intercept = {intercept:.4g} TMRCA = {tmrca:.3f} "
                f"({decimal_to_calendar_date(tmrca, fmt='%Y-%b-%d')})")

    sizes = [pointSizeFxn(k) for k in tipOrder]
    cs = [colourFxn(k) for k in tipOrder]

    if outlierThres is None: ## default outlier threshold is residual standard deviation
        residuals = {k.name: float(k.height - (k.absoluteTime * slope + intercept)) for k in tipOrder}
        justResiduals = [residuals[k.name] for k in tipOrder]
        sigma = np.sqrt(np.sum(np.pow(justResiduals,2)) / (len(tipOrder) - 2))
        outlierThres = 2 * sigma

    outliers = [k for k in tipOrder if abs(k.height - (k.absoluteTime * slope + intercept)) >= outlierThres]

    if plotRegression:

        x_grid = np.linspace(min(xs), max(xs))
        y_grid = [x * slope + intercept for x in x_grid]

        if orientation == 'vertical':
            x_grid, y_grid = y_grid, x_grid

        if 'color' not in localLineKwargs: localLineKwargs['color'] = 'k'
        if 'lw' not in localLineKwargs and 'linewidth' not in localLineKwargs: localLineKwargs['lw'] = 3
        if 'ls' not in localLineKwargs and 'linestyle' not in localLineKwargs: localLineKwargs['ls'] = '--'
        ax.plot(x_grid, y_grid, **localLineKwargs)

    if orientation == 'vertical':
        xs, ys = ys, xs

    if 'zorder' not in localPointKwargs: localPointKwargs['zorder'] = 4
    if 'edgecolor' not in localPointKwargs: localPointKwargs['edgecolor'] = 'none'
    ax.scatter(
            xs,
            ys,
            s=sizes,
            facecolor=cs,
            **localPointKwargs,
        )  ## put a circle at each tip
    if outline:
        os = [outlineSizeFxn(k) for k in tipOrder]
        outlierColour = 'darkred' if outlierColour is None else outlierColour
        ocs = [outlierColour if (highlightOutliers and k in outliers) else outlineColourFxn(k) for k in tipOrder]
        localPointKwargs['zorder'] -= 1 ## decrease zorder for outlines
        ax.scatter(
            xs,
            ys,
            s=os,
            facecolor=ocs,
            **localPointKwargs,
        )  ## put a circle at each tip

    for k in tipOrder:
        if np.diff(k.absoluteTimeRange)[0] > 1e-10:
            uxs, uys = k.absoluteTimeRange, [k.height, k.height]
            if orientation == 'vertical':
                uxs, uys = uys, uxs
            ax.plot(uxs, uys, color = 'k')

    if plotTree:

        xFxn = lambda k: k.absoluteTime if k.is_leaf() else (k.height - intercept) / slope
        yFxn = lambda k: k.height

        if orientation == 'vertical':
            xFxn, yFxn = yFxn, xFxn

        if 'connectionType' in localTreeKwargs and localTreeKwargs['connectionType'] != 'direct':
            warnings.warn(f"plot_root_to_tip does not support connectionType other than 'direct'.")
        localTreeKwargs['connectionType'] = 'direct'
        if 'alpha' not in localTreeKwargs: localTreeKwargs['alpha'] = 0.05

        tree.plot_tree(ax, xCoordinateFxn = xFxn, yCoordinateFxn = yFxn, **localTreeKwargs)

    return (outliers, slope, intercept, residuals)


def plot_skygrid(ax, logFile, burnin=None, mostRecent=None, hpdLvl=0.95, orientation='horizontal', logAxis=True, plotRootHPD=True, cutoff=None, gridPoints=None, **kwargs):
    """
    Plot a BEAST skygrid trajectory from a tab-delimited log file.

    HPD intervals are summarized with :func:`baltic.bt_utils.hpd`.

    A skygrid with ``M`` grid points has ``M + 1`` population sizes
    (``skygrid.logPopSize1`` ... ``skygrid.logPopSize{M+1}``). Population size
    ``i`` is plotted at height ``0`` for ``i = 1`` and at grid point ``i - 1``
    otherwise, with heights measured back in time from the most recent tip.
    By default the grid points are taken to be evenly spaced between the most
    recent tip and the cutoff, read from the ``skygrid.cutOff`` column of the
    log. When the log has no such column (e.g. when grid points were specified
    externally in the XML) pass either *cutoff* or *gridPoints*.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw the skygrid.
    logFile : str or path-like
        Path to the BEAST log file containing ``skygrid.logPopSize`` columns.
    burnin : int or float, optional
        Minimum MCMC state to retain.
    mostRecent : float, optional
        Most recent sampling date used to convert heights to calendar time.
    hpdLvl : float, default=0.95
        Highest posterior density interval to plot.
    orientation : {"horizontal", "vertical"}, default="horizontal"
        Orientation of the plotted summary.
    logAxis : bool, default=True
        If ``True``, use a logarithmic axis for population size.
    plotRootHPD : bool, default=True
        If ``True``, draw the HPD interval for the root date.
    cutoff : float, optional
        Skygrid cutoff (height of the last grid point, in years before the
        most recent tip). Grid points are evenly spaced between ``0`` and
        *cutoff*. Required if the log has no ``skygrid.cutOff`` column and
        *gridPoints* is not given; must agree with the log if it has one.
        Cannot be combined with *gridPoints*.
    gridPoints : sequence of float, optional
        Explicit grid point heights (years before the most recent tip), for
        unevenly spaced grids. Either the ``M`` grid points as given to BEAST
        (one fewer than the number of population sizes), or the same list
        with a leading ``0`` (as many values as population sizes). Values must
        be strictly increasing and positive (apart from the leading ``0``).
        If the log has a ``skygrid.cutOff`` column, the last grid point must
        match it.
    \\*\\*kwargs : dict, optional
        Additional keyword arguments forwarded to the plotting primitives.

    **Returns**

    matplotlib.axes.Axes
        The input axes.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> from baltic import curonia
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_skygrid(ax, "skygrid.log", burnin=1000000, mostRecent=2024.0)  # doctest: +SKIP
    <...Axes...>
    >>> curonia.plot_skygrid(ax, "skygrid.log", gridPoints=[0.1, 0.25, 0.5, 1.0, 2.0])  # doctest: +SKIP
    <...Axes...>
    """
    localKwargs = dict(kwargs)

    import csv
    from baltic.bt_utils import hpd

    assert mostRecent is None or isinstance(mostRecent, float) or isinstance(mostRecent, int), f"mostRecent value '{mostRecent}' not recognised. Must be None, float or int"
    assert orientation in ['horizontal', 'vertical'], f"Orientation {orientation} not recognised. Must be 'horizontal' or 'vertical'"

    func_logger = logging.getLogger("baltic.bt_utils.plot_skygrid")
    func_logger.setLevel(logging.INFO)
    func_logger.propagate = False

    if not func_logger.handlers:
        import sys
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter("[plot_skygrid] %(message)s"))
        handler.setLevel(logging.INFO)
        func_logger.addHandler(handler)

    if burnin == None:
        burnin = 10e6
        # logger.warning('No burnin set, defaulting to 10M states.')

    handle = open(logFile,'r')
    reader = csv.DictReader((line for line in handle if line.startswith('#') == False), delimiter = '\t')
    header = reader.fieldnames

    assert cutoff is None or gridPoints is None, "Provide either cutoff or gridPoints, not both"
    assert cutoff is None or (isinstance(cutoff, (float, int)) and not isinstance(cutoff, bool) and cutoff > 0), f"cutoff value '{cutoff}' not recognised. Must be a positive float or int"
    assert any(k.startswith('skygrid.logPopSize') for k in header), "Missing skygrid.logPopSize columns"
    logHasCutoff = 'skygrid.cutOff' in header
    assert logHasCutoff or cutoff is not None or gridPoints is not None, "Missing skygrid.cutOff column; provide cutoff or gridPoints"

    def compute_skygrid_interval(lineDict):
        """
        Computes root date and most recent date from log file or provided most recent date (otherwise time is years before most recent date)
        """
        rootHeightCandidates = ['treeModel.rootHeight', 'rootHeight']

        rootDate, mostRecentDate = None, None

        if mostRecent is None and 'age(root)' in lineDict: ## determining most recent date from rootDate
            rootDate = float(lineDict['age(root)'])
            mostRecentDate = rootDate + next((float(lineDict[candidate]) for candidate in rootHeightCandidates if candidate in lineDict), None)
            assert mostRecentDate is not None, f"Unable to identify most recent tip date from log file provided. None of the expected parameters required for calculation ({', '.join(rootHeightCandidates)}) found in log file."

        elif mostRecent is None or isinstance(mostRecent, float) or isinstance(mostRecent, int): ##
            rootDate = next((float(lineDict[candidate]) for candidate in rootHeightCandidates if candidate in lineDict), None)
            assert rootDate is not None and rootDate != '', f"Unable to identify root / tree height from log file provided. None of the expected parameters {', '.join(rootHeightCandidates)} found in log file."

            if mostRecent is None:
                rootDate *= -1 ## not most recent date provided, root date will be in years before most recent tip
                mostRecentDate = 0.0
            else:
                mostRecentDate = mostRecent

        return rootDate, mostRecentDate

    skygridPopSizes = sorted([key for key in header if key.startswith('skygrid.logPopSize')], key = lambda f: int(f.replace('skygrid.logPopSize', '')))

    skygrid = {key: [] for key in skygridPopSizes}
    rootAge = []
    logCutoff = None

    storeMostRecent = None

    for l in reader:
        state = int(l['state'])
        if state >= burnin:
            for key in skygridPopSizes:
                popSize = float(l[key])
                skygrid[key].append(popSize)

            rootAgeParam, mostRecentDate = compute_skygrid_interval(l)

            if storeMostRecent:
                assert mostRecentDate == storeMostRecent, f"Estimated recent date ({mostRecentDate}) differs from previous MCMC state ({storeMostRecent}). This can happen when tip dates sampled during MCMC become the most recent tip dates. Check the XML that produced the log file."
            rootAge.append(rootAgeParam)

            if logHasCutoff and logCutoff is None:
                logCutoff = float(l['skygrid.cutOff'])

            storeMostRecent = mostRecentDate
    handle.close()

    nPopSizes = len(skygridPopSizes)

    if gridPoints is not None:
        heights = np.asarray(gridPoints, dtype=float)
        assert heights.ndim == 1, "gridPoints must be a one-dimensional sequence of numbers"
        if len(heights) == nPopSizes - 1:
            heights = np.concatenate(([0.0], heights))
        assert len(heights) == nPopSizes, f"gridPoints has {len(gridPoints)} values, but the log has {nPopSizes} population sizes. Expected {nPopSizes - 1} grid points (or {nPopSizes} with a leading 0)"
        assert heights[0] == 0.0, f"gridPoints with {nPopSizes} values must start at 0, got {heights[0]}"
        assert np.all(np.isfinite(heights)), "gridPoints must be finite"
        assert np.all(np.diff(heights) > 0), "gridPoints must be strictly increasing and positive"
        if logCutoff is not None:
            assert np.isclose(heights[-1], logCutoff), f"Last grid point ({heights[-1]}) does not match skygrid.cutOff in log ({logCutoff})"
    else:
        if cutoff is None:
            cutoff = logCutoff
        elif logCutoff is not None:
            assert np.isclose(cutoff, logCutoff), f"cutoff ({cutoff}) does not match skygrid.cutOff in log ({logCutoff})"
        heights = np.linspace(0.0, cutoff, nPopSizes)

    end = mostRecentDate

    xs = end - heights[::-1]

    ys = [np.pow(np.e, np.mean(skygrid[key])) for key in skygridPopSizes[::-1]]
    y_lower, y_upper = zip(*[np.pow(np.e, hpd(skygrid[key], hpdLvl)) for key in skygridPopSizes[::-1]])

    fillPlotFxn = ax.fill_between
    if orientation == 'vertical':
        fillPlotFxn = ax.fill_betweenx

    if 'facecolor' not in localKwargs and 'fc' not in localKwargs: localKwargs['facecolor'] = 'lightskyblue'
    fillPlotFxn(xs, y_lower, y_upper, zorder = 9, **localKwargs)
    if orientation == 'vertical':
        xs, ys = ys, xs

    ax.plot(xs, ys, color = 'k', lw = 2, zorder = 10) ## plot mean

    if plotRootHPD: ## plotting root HPD lines
        rootPlotFxn = ax.axvline
        if orientation == 'vertical':
            rootPlotFxn = ax.axhline

        rootMean = np.mean(rootAge)
        rootLo, rootHi = hpd(rootAge, hpdLvl)

        if isinstance(mostRecent, float) or isinstance(mostRecent, int):
            rootMean = end - rootMean
            rootLo = end - rootLo
            rootHi = end - rootHi

        rootPlotFxn(rootMean, color = 'dimgray', zorder = 10)
        rootPlotFxn(rootLo, color = 'dimgray', ls = '--', zorder = 10)
        rootPlotFxn(rootHi, color = 'dimgray', ls = '--', zorder = 10)

    if logAxis:
        if orientation == 'horizontal':
            ax.set_yscale('log')
        elif orientation == 'vertical':
            ax.set_xscale('log')

    return ax


def connect_tree_to_map(
    treeAx,
    mapAx,
    tree,
    tipCoordinates,
    destinationProjection,
    targetFxn=None,
    shoulderPositionFxn=None,
    colourFxn=None,
    originProjection=None,
    treePositionFxn=None,
    **lineKwargs,
):
    """
    treeAx is the Axes object where the tree is plotted already.
    mapAx is the Axes object where the map is plotted already.
    tree is a :class:`baltic.tree.Tree` object.
    tipCoordinates is a dict of {tip_name: (x, y)} coordinates.
    destinationProjection is a cartopy ccrs projection object used in mapAx Axes.
    targetFxn is a filtering function for tree tips (default: always True).
    shoulderPositionFxn optionally routes connections through an intermediate
    tree-axis position.
    treePositionFxn optionally returns the plotted position of each tree tip.
    colourFxn returns the colour of a tip.
    originProjection is a cartopy ccrs object used to transform the coordinate system of tipCoordinates (default: ccrs.PlateCarree()).
    Destinations outside the projection domain or current map extent are skipped, so set the final map extent before calling this function.

    **Parameters**

    treeAx : matplotlib.axes.Axes
        Axes containing the tree plot.

    mapAx : matplotlib.axes.Axes
        Axes containing the map plot.

    tree : :class:`baltic.tree.Tree`
        Tree whose tips will be connected to geographic coordinates.

    tipCoordinates : dict
        Mapping from tip name to ``(latitude, longitude)`` coordinates.

    destinationProjection : object
        Cartopy projection used by ``mapAx``.

    targetFxn : callable, optional
        Predicate selecting which tips to connect.

    shoulderPositionFxn : callable, optional
        Function returning either an intermediate x-position or an already
        projected ``(x, y)`` position on the tree panel before routing to the
        map.

    treePositionFxn : callable, optional
        Function mapping each tip to its plotted ``(x, y)`` position. This can
        use :meth:`baltic.tree.Tree.project_circular_point` for circular trees.

    colourFxn : callable, optional
        Function mapping tips to connector colours.

    originProjection : object, optional
        Projection in which ``tipCoordinates`` are defined.

    \\*\\*lineKwargs : dict, optional
        Additional keyword arguments forwarded to connector plotting.

    **Returns**

    tuple[matplotlib.axes.Axes, matplotlib.axes.Axes]
        ``(treeAx, mapAx)``, the two input axes.

    **Notes**

    Requires ``cartopy`` for the map axes and its projections. It is not a
    ``baltic`` dependency and is not in the conda environment, so install it
    separately (``pip install 'baltic[maps]'`` or ``conda install -c conda-forge cartopy``) before use. This is why
    the example below is not executed.

    **Examples**

    >>> import cartopy.crs as ccrs  # doctest: +SKIP
    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="divergence")
    >>> fig = plt.figure()  # doctest: +SKIP
    >>> tree_ax = fig.add_subplot(121)  # doctest: +SKIP
    >>> map_ax = fig.add_subplot(122, projection=ccrs.PlateCarree())  # doctest: +SKIP
    >>> ll.plot_tree(tree_ax)  # doctest: +SKIP
    >>> tip_coords = {"A": (40.0, -74.0), "B": (51.5, -0.1), "C": (35.7, 139.7)}
    >>> curonia.connect_tree_to_map(tree_ax, map_ax, ll, tip_coords, ccrs.PlateCarree())  # doctest: +SKIP
    """
    from matplotlib.patches import ConnectionPatch
    ccrs = _import_optional("cartopy.crs", "cartopy", "maps")
    from baltic.bt_utils import desaturate_cmap

    if originProjection is None: originProjection = ccrs.PlateCarree()
    if targetFxn is None: targetFxn = lambda k: True

    cmap = desaturate_cmap(mpl.cm.Spectral, 0.6)
    if colourFxn is None: colourFxn = lambda k: cmap(k.y / tree.ySpan)

    localLineKwargs = dict(lineKwargs)


    for k in tree.get_external(targetFxn):
        assert k.name in tipCoordinates, f"Tip {k.name} coordinates not found in tipCoordinates dict"

        fc = colourFxn(k)

        lat, lon = tipCoordinates[k.name]
        mapX, mapY = destinationProjection.transform_point(lon, lat, src_crs=originProjection) ## convert to plotted map coordinates

        if not np.all(np.isfinite((mapX, mapY))):
            continue

        xMin, xMax = sorted(mapAx.get_xlim())
        yMin, yMax = sorted(mapAx.get_ylim())
        if not (xMin <= mapX <= xMax and yMin <= mapY <= yMax):
            continue

        if treePositionFxn is None:
            tipX, tipY = k.x, k.y
        else:
            tipX, tipY = treePositionFxn(k)

        if shoulderPositionFxn is None:
            x, y = tipX, tipY
        else:
            shoulderPosition = shoulderPositionFxn(k)
            if np.isscalar(shoulderPosition):
                x, y = shoulderPosition, k.y
            else:
                x, y = shoulderPosition

        connection = ConnectionPatch(xyA=(x, y),
                                     coordsA=treeAx.transData,
                                     axesA=treeAx,
                                     xyB=(mapX, mapY),
                                     coordsB=mapAx.transData,
                                     axesB=mapAx,
                                     color=fc, **localLineKwargs) ## colour, line style, linewidth, order, transparency
        if shoulderPositionFxn is not None:
            treeAx.plot([tipX, x], [tipY, y], color=fc, **localLineKwargs) ## line from the tip to the shoulder position

        mapAx.add_artist(connection)

    return treeAx, mapAx


def plot_tangled_chain(ax, treeList, colourDict=None, padding=None, treeSpaceFxn=None, treeSpace=None, normaliseY=True, treeKwargs={}, pointKwargs={}, **kwargs):
    """
    Plot a sequence of trees joined by tip-matching connector lines.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw the chain.
    treeList : list[:class:`baltic.tree.Tree`]
        Trees to plot from left to right.
    colourDict : dict, optional
        Mapping from tip name to connector colour.
    padding : float, optional
        Fraction of inter-tree spacing used for horizontal connector shoulders.
    treeSpaceFxn, treeSpace : optional
        Fixed or callable spacing between consecutive trees.
    normaliseY : bool, default=True
        If ``True``, scale each tree's vertical extent to the unit interval.
    treeKwargs, pointKwargs : dict, optional
        Keyword arguments forwarded to :meth:`baltic.tree.Tree.plot_tree` and
        :meth:`baltic.tree.Tree.plot_points`.
    \\*\\*kwargs : dict, optional
        Additional keyword arguments passed to the connector ``LineCollection``.

    **Returns**

    list[:class:`baltic.tree.Tree`]
        The input tree list after coordinates have been assigned.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> trees = [
    ...     bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="divergence"),
    ...     bt.make_tree("((A:1.0,C:1.0):1.0,B:1.5);", treeType="divergence"),
    ... ]
    >>> for tree in trees:
    ...     tree.sort_branches()
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_tangled_chain(ax, trees)
    [...]
    """
    from matplotlib.collections import LineCollection

    localKwargs = dict(kwargs)
    localTreeKwargs = dict(treeKwargs)
    localPointKwargs = dict(pointKwargs)

    if treeSpace is not None and treeSpaceFxn is not None: ## treeSpace is how much space is left between consecutive trees, takes current tree if specified as a function
        raise ValueError(
            "Cannot specify both treeSpace and treeSpaceFxn. Please use only one."
        ) ## should be a warning, since this eventuality is handled in the next line
    if treeSpace is None and treeSpaceFxn is None:
        treeSpaceFxn = lambda k: treeList[0].treeHeight * 0.20 ## 20% of first tree height is space between all trees
    elif treeSpaceFxn is None:
        treeSpaceFxn = lambda k: treeSpace

    if padding is None: ## padding is proportion of treeSpace protrudes beyond previous tree and before next tree (0 == line finishes at last tip of current tree and goes to root of next, 0.5 == line goes to middle between consecutive trees and switches abruptly)
        padding = 0.1
    else:
        assert 0.0 <= padding <= 0.5, f"Padding (given as {padding}) should be a float between 0 and 0.5."

    if colourDict is None: ## colourMap is dict that assigns colours to tips according to their y-axis order in first tree

        colourDict = {}

        cmap = desaturate_cmap(mpl.cm.Spectral, 0.6)
        firstTreeTips = treeList[0].get_external()

        for i,k in enumerate(sorted(firstTreeTips, key = lambda q: q.y)):
            colourDict[k.name] = cmap(i / (len(firstTreeTips) - 1))
    else:
        assert isinstance(colourDict, dict), f"colourDict must be class dict, not {type(colourDict)}"

    if 'coordinateFxn' in localTreeKwargs: logger.warning(f"Custom x coordinate function for tree was specified but will be overriden for tangled chain visualisation.")
    # if 'xCoordinateFxn' not in localTreeKwargs: localTreeKwargs['xCoordinateFxn'] = lambda k: k.x + cumulativeX

    if len(localPointKwargs) > 0: ## tip points are required - override xCoordinateFxn, assign default colours if nothing specified
        # if 'xCoordinateFxn' in localPointKwargs: logger.warning(f"Custom x coordinate function for points was specified but will be overriden for tangled chain visualisation.")
        # localPointKwargs['xCoordinateFxn'] = lambda k: k.x + cumulativeX

        if 'colour' not in localPointKwargs and 'colourFxn' not in localPointKwargs:
            logger.warning(f"Point colours were not specified, defaulting to tangled chain colour defaults. This may cause issues if targetFxn is not set to identify tips.")
            localPointKwargs['colourFxn'] = lambda k: colourMap[k.name]

    ## compute tree coordinates in tangled chain organisation
    cumulativeX = 0 ## tracks x coordinate as we plot consecutive trees
    for t in range(len(treeList)):
        spaceUnit = treeSpaceFxn(treeList[t])

        treeList[t]._assign_tree_coordinates()

        for k in treeList[t].Objects:
            k.x = cumulativeX + k.x

        cumulativeX += treeList[t].treeHeight + spaceUnit ## increment x-axis


    connectionCoordinates = []
    connectionColours = []

    xCoordinateFxn = lambda k: k.x
    cumulativeX = 0

    for curTree, nexTree in zip(treeList, treeList[1:]): ## iterate over pairs of consecutive trees

        if normaliseY:
            yCoordinateFxn = lambda k: k.y / curTree.ySpan
        else:
            yCoordinateFxn = lambda k: k.y

        curTree.plot_tree(ax, recomputeCoordinates=False, autoSort=False, xCoordinateFxn=xCoordinateFxn, yCoordinateFxn=yCoordinateFxn, **localTreeKwargs) ## plot current tree

        if len(localPointKwargs) > 0:
            curTree.plot_points(ax, recomputeCoordinates=False, xCoordinateFxn=xCoordinateFxn, yCoordinateFxn=yCoordinateFxn, **localPointKwargs) ## add points if specified

        for curTip in curTree.get_external(): ## iterate over tips in current tree
            c = colourDict[curTip.name] if curTip.name in colourDict else 'lightgray'

            nexTip = nexTree.get_external(filterFxn = lambda k: k.name == curTip.name) ## identify matching tip
            if len(nexTip)>0:
                nexTip = nexTip[0]
                curX = curTip.x
                curY = curTip.y

                lineAfterX = cumulativeX + curTree.treeHeight + spaceUnit * padding
                lineBeforeX = cumulativeX + curTree.treeHeight + spaceUnit * (1 - padding)

                nexX = nexTip.x
                nexY = nexTip.y

                if normaliseY: ## tip position is fraction between 0 and 1
                    curY /= curTree.ySpan
                    nexY /= nexTree.ySpan

                connectionCoordinates.append([(curX, curY),
                                              (lineAfterX, curY),
                                              (lineBeforeX, nexY),
                                              (nexX, nexY)]) ## coordinates of tangled line
                connectionColours.append(c) ## colour of tangled line

        cumulativeX += curTree.treeHeight + spaceUnit

    if normaliseY:
        yCoordinateFxn = lambda k: k.y / nexTree.ySpan

    nexTree.plot_tree(ax, recomputeCoordinates=False, autoSort=False, xCoordinateFxn=xCoordinateFxn, yCoordinateFxn=yCoordinateFxn, **localTreeKwargs) ## plot last tree
    if len(localPointKwargs) > 0:
        nexTree.plot_points(ax, recomputeCoordinates=False, xCoordinateFxn=xCoordinateFxn, yCoordinateFxn=yCoordinateFxn, **localPointKwargs) ## plot its points

    if 'zorder' not in localKwargs: localKwargs['zorder'] = 0
    ax.add_collection(LineCollection(connectionCoordinates, color=connectionColours, **localKwargs)) ## add tangled lines

    return treeList


def plot_tanglegram(ax, tree1, tree2, colourDict=None, treeSpace=None, padding=None, normaliseY=True, treeKwargs={}, pointKwargs={}, **kwargs):
    """
    Plot two trees facing each other, joined by tip-matching connector lines.

    Unlike :func:`plot_tangled_chain`, which lays an arbitrary number of trees
    end to end all growing in the same direction, this plots exactly two
    trees as a classic face-to-face tanglegram: ``tree1`` grows left-to-right
    as usual and ``tree2`` is mirrored to grow right-to-left, so that
    matching tips meet in the middle.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw the tanglegram.
    tree1, tree2 : :class:`baltic.tree.Tree`
        Trees to plot. ``tree1`` is drawn on the left, ``tree2`` on the right (mirrored).
    colourDict : dict, optional
        Mapping from tip name to connector colour. Tips shared by both trees
        but missing from ``colourDict`` default to ``'lightgray'``. Tips
        present in only one tree are not connected.
    treeSpace : float, optional
        Horizontal space left between the two trees. Defaults to 30% of the taller tree's height.
    padding : float, optional
        Fraction of ``treeSpace`` used for horizontal connector shoulders
        (0 == line finishes at the tip and bends abruptly at the matching
        tip, 0.5 == line bends midway between the two trees).
    normaliseY : bool, default=True
        If ``True`` (default), scale each tree's vertical extent to the unit
        interval, so trees with different tip counts still line up.
    treeKwargs, pointKwargs : dict, optional
        Keyword arguments forwarded to :meth:`baltic.tree.Tree.plot_tree` and
        :meth:`baltic.tree.Tree.plot_points` for both trees.
    \\*\\*kwargs : dict, optional
        Additional keyword arguments passed to the connector ``LineCollection``.

    **Returns**

    tuple[:class:`baltic.tree.Tree`, :class:`baltic.tree.Tree`]
        ``(tree1, tree2)`` after coordinates have been assigned.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> tree1 = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="divergence")
    >>> tree2 = bt.make_tree("((A:1.0,C:1.0):1.0,B:1.5);", treeType="divergence")
    >>> for tree in (tree1, tree2):
    ...     tree.sort_branches()
    >>> fig, ax = plt.subplots()
    >>> returned1, returned2 = curonia.plot_tanglegram(ax, tree1, tree2)
    >>> returned1 is tree1, returned2 is tree2
    (True, True)
    >>> all(branch.x is not None for branch in returned1.Objects)
    True
    """
    from matplotlib.collections import LineCollection

    localKwargs = dict(kwargs)
    localTreeKwargs = dict(treeKwargs)
    localPointKwargs = dict(pointKwargs)

    if padding is None: ## padding is proportion of treeSpace that the connector shoulders occupy (0 == line finishes at last tip and starts abruptly at matching tip, 0.5 == line bends midway between trees)
        padding = 0.1
    else:
        assert 0.0 <= padding <= 0.5, f"Padding (given as {padding}) should be a float between 0 and 0.5."

    tree1._assign_tree_coordinates() ## computes tree1.x, tree1.y, tree1.ySpan
    tree2._assign_tree_coordinates()

    if treeSpace is None:
        treeSpace = max(tree1.treeHeight, tree2.treeHeight) * 0.3

    if colourDict is None: ## colourDict is dict that assigns colours to tips according to their y-axis order in tree1
        colourDict = {}

        cmap = desaturate_cmap(mpl.cm.Spectral, 0.6)
        tree1Tips = tree1.get_external()

        for i, k in enumerate(sorted(tree1Tips, key=lambda q: q.y)):
            colourDict[k.name] = cmap(i / (len(tree1Tips) - 1)) if len(tree1Tips) > 1 else cmap(0.5)
    else:
        assert isinstance(colourDict, dict), f"colourDict must be class dict, not {type(colourDict)}"

    if 'xCoordinateFxn' in localTreeKwargs or 'xCoordinateFxn' in localPointKwargs:
        logger.warning("Custom x coordinate function was specified but will be overriden for tanglegram visualisation.")
        localTreeKwargs.pop('xCoordinateFxn', None)
        localPointKwargs.pop('xCoordinateFxn', None)

    if len(localPointKwargs) > 0: ## tip points are required - assign default colours if nothing specified
        if 'colour' not in localPointKwargs and 'colourFxn' not in localPointKwargs:
            logger.warning("Point colours were not specified, defaulting to tanglegram colour defaults. This may cause issues if targetFxn is not set to identify tips.")
            localPointKwargs['colourFxn'] = lambda k: colourDict.get(k.name, 'lightgray')

    tree1XFxn = lambda k: k.x ## tree1 grows left-to-right as normal
    tree2XFxn = lambda k: tree1.treeHeight + treeSpace + (tree2.treeHeight - k.x) ## tree2 is mirrored to grow right-to-left, starting after tree1 + the gap between trees

    tree1YFxn = (lambda k: k.y / tree1.ySpan) if normaliseY else (lambda k: k.y)
    tree2YFxn = (lambda k: k.y / tree2.ySpan) if normaliseY else (lambda k: k.y)

    tree1.plot_tree(ax, recomputeCoordinates=False, autoSort=False, xCoordinateFxn=tree1XFxn, yCoordinateFxn=tree1YFxn, **localTreeKwargs)
    tree2.plot_tree(ax, recomputeCoordinates=False, autoSort=False, xCoordinateFxn=tree2XFxn, yCoordinateFxn=tree2YFxn, **localTreeKwargs)

    if len(localPointKwargs) > 0:
        tree1.plot_points(ax, recomputeCoordinates=False, xCoordinateFxn=tree1XFxn, yCoordinateFxn=tree1YFxn, **localPointKwargs)
        tree2.plot_points(ax, recomputeCoordinates=False, xCoordinateFxn=tree2XFxn, yCoordinateFxn=tree2YFxn, **localPointKwargs)

    tree1Tips = {k.name: k for k in tree1.get_external()}
    tree2Tips = {k.name: k for k in tree2.get_external()}
    sharedNames = set(tree1Tips) & set(tree2Tips)

    onlyTree1 = set(tree1Tips) - sharedNames
    onlyTree2 = set(tree2Tips) - sharedNames
    if onlyTree1: logger.warning(f"{len(onlyTree1)} tip(s) present in tree1 but not tree2, will not be connected: {sorted(onlyTree1)}")
    if onlyTree2: logger.warning(f"{len(onlyTree2)} tip(s) present in tree2 but not tree1, will not be connected: {sorted(onlyTree2)}")

    lineAfterX = tree1.treeHeight + treeSpace * padding ## connector x position just past tree1's tips
    lineBeforeX = tree1.treeHeight + treeSpace * (1 - padding) ## connector x position just before tree2's tips

    connectionCoordinates = []
    connectionColours = []
    for name in sorted(sharedNames, key=lambda q: tree1Tips[q].y): ## iterate over shared tips in tree1's y order
        tip1 = tree1Tips[name]
        tip2 = tree2Tips[name]

        y1 = tree1YFxn(tip1)
        y2 = tree2YFxn(tip2)

        connectionCoordinates.append([(tree1XFxn(tip1), y1),
                                       (lineAfterX, y1),
                                       (lineBeforeX, y2),
                                       (tree2XFxn(tip2), y2)]) ## coordinates of tangle line
        connectionColours.append(colourDict.get(name, 'lightgray')) ## colour of tangle line

    if 'zorder' not in localKwargs: localKwargs['zorder'] = 0
    ax.add_collection(LineCollection(connectionCoordinates, color=connectionColours, **localKwargs)) ## add tangle lines

    return tree1, tree2


def plot_gradient_clade_tree(ax, tree, designatedNodes=None, nodeDesignationFxn=None,
    colour=None, colourFxn=None,
    controlPointFraction=0.1,
    tipLen=0.5,
    padY=0.5,
    outlineColour=None, outlineColourFxn=None,
    minAlpha=0.0, maxAlpha=0.4,
    outline=True,
    precision=50,
    outlineKwargs=None, treeKwargs=None, cladeBranchKwargs=None,
    ):
    """
    Plot tree into axes with designated nodes (via list or function) being shown as a gradient.

    Inspired by JT McCrone's visualisation: https://www.nature.com/articles/s41586-022-05200-3
    Initially implemented by Karthik Gangavarapu.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw the gradient clades.

    tree : :class:`baltic.tree.Tree`
        Tree providing the branch geometry.

    designatedNodes : sequence, optional
        Explicit nodes to render as gradient clades.

    nodeDesignationFxn : callable, optional
        Predicate selecting nodes to render as gradient clades.

    colour, colourFxn : optional
        Constant fill colour or colour function for gradient clades.

    controlPointFraction : float, default=0.1
        Fraction of clade length used to place Bézier control points.

    tipLen : float, default=0.5
        Fraction of descendant branch length shown with the fading overlay.

    padY : float, default=0.5
        Vertical padding around each gradient clade envelope.

    outlineColour, outlineColourFxn : optional
        Constant outline colour or outline colour function.

    minAlpha, maxAlpha : float, optional
        Alpha range used for the gradient fill.

    outline : bool, default=True
        If ``True``, draw clade outline curves.

    precision : int, default=50
        Number of interpolation steps used for clade geometry.

    outlineKwargs : dict, optional
        Additional keyword arguments forwarded to clade outline plotting.

    treeKwargs : dict, optional
        Additional keyword arguments forwarded to the surrounding tree plot.

    cladeBranchKwargs : dict, optional
        Additional keyword arguments forwarded to descendant branch segments.

    **Returns**

    matplotlib.axes.Axes
        The input axes.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("(((A:1.0,B:1.0):1.0,C:1.0):1.0,D:1.0);", treeType="time")
    >>> ll.sort_branches()
    >>> ll.set_absolute_time(2024.0)
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_gradient_clade_tree(ax, ll, designatedNodes=[ll.find_MRCA("A", "B")])
    <...Axes...>
    """
    from matplotlib.patches import Polygon
    from matplotlib.collections import LineCollection
    from baltic.bt_utils import draw_gradient_polygon, five_point_bezier

    if designatedNodes is not None and nodeDesignationFxn is not None:
        raise ValueError(
            "Cannot specify both designatedNodes and nodeDesignationFxn. Please use only one."
        )
    if designatedNodes is None and nodeDesignationFxn is None:
        raise ValueError(
            "Must specify either designatedNodes or nodeDesignationFxn."
        )
    if nodeDesignationFxn is None:
        nodeDesignationFxn = lambda k: k in designatedNodes

    if colour is not None and colourFxn is not None:
        raise ValueError(
            "Cannot specify both colour and colourFxn. Please use only one."
        ) ## should be a warning, since this eventuality is handled in the next line
    if colour is None and colourFxn is None:
        colourFxn = lambda k: "k"
    elif colourFxn is None:
        colourFxn = lambda k: colour

    if outlineColour is not None and outlineColourFxn is not None:
        raise ValueError(
            "Cannot specify both outlineColour and outlineColourFxn. Please use only one."
        ) ## should be a warning, since this eventuality is handled in the next line
    if outlineColour is None and outlineColourFxn is None:
        outlineColourFxn = lambda k: colourFxn(k)
    elif outlineColourFxn is None:
        outlineColourFxn = lambda k: outlineColour

    assert 0.0 <= maxAlpha <= 1.0 and 0.0 <= minAlpha <= 1.0, f"minAlpha ({minAlpha}) and maxAlpha ({maxAlpha}) must be in range [0.0, 1.0]."
    assert maxAlpha >= minAlpha, f"maxAlpha must be greater than minAlpha. Currently minAlpha is {minAlpha} and maxAlpha is {maxAlpha}"

    localOutlineKwargs = dict(outlineKwargs) if outlineKwargs else dict()
    localTreeKwargs = dict(treeKwargs) if treeKwargs else dict()
    localCladeBranchKwargs = dict(cladeBranchKwargs) if cladeBranchKwargs else dict()
    if 'linewidth' not in localCladeBranchKwargs and 'lw' not in localCladeBranchKwargs: localCladeBranchKwargs['lw'] = 2
    assert 'color' not in localCladeBranchKwargs, f"Not allowed to specify 'color' in cladeBranchKwargs, branch colour in gradient clades is handled by either colour or colourFxn parameters."

    gradientClades = tree.get_internal(nodeDesignationFxn)
    assert len(gradientClades) > 0, f"No nodes specified."

    gradientSubtrees = set()
    done = set()

    for node in sorted(gradientClades, key=lambda k: len(k.leaves)): ## iterate over designated nodes starting from smallest clades

        startX = node.absoluteTime
        startY = node.y

        subtree = tree.traverse_tree(node, includeCondition=lambda k: True)
        gradientSubtrees = gradientSubtrees.union(subtree)
        descendants = [leaf for leaf in subtree if leaf.is_leaflike()] ## only keep leaves

        if len(descendants) == 0:
            return ax

        yLo, yHi = node.yRange
        yLo -= padY
        yHi += padY

        endX = max([k.absoluteTime for k in descendants]) ## endX

        cladeLen = endX - startX

        startingPoint = (startX, startY) ## where clade begins
        earlyX = startX + cladeLen * controlPointFraction * 0.5
        midX = startX + cladeLen * controlPointFraction

        cpLo = [startingPoint,
                (earlyX, yLo),
                (earlyX, yLo),
                (midX, yLo),
                (endX, yLo)]

        cpHi = [startingPoint,
                (earlyX, yHi),
                (earlyX, yHi),
                (midX, yHi),
                (endX, yHi)]

        loXY = list(zip(*five_point_bezier(cpLo, precision=precision)))
        hiXY = list(zip(*five_point_bezier(cpHi, precision=precision)))

        xy = np.vstack([[startX, startY], loXY, hiXY[::-1]]) ## gradient clade coordinates: starting point -> lower fan -> upper fan (reversed coords)

        draw_gradient_polygon(ax=ax, polygonXY=xy, extent=[startX, endX, yLo, yHi], axis='x', reverse=True,
                              colour=colourFxn(node), minAlpha=minAlpha, maxAlpha=maxAlpha)

        if outline: ## plotting outline
            assert 'color' not in localOutlineKwargs, f"Not allowed to specify 'color' in outlineKwargs, outline colour is handled by either outlineColour or outlineColourFxn parameters."
            ax.plot(*list(zip(*loXY)), color=outlineColourFxn(node), **localOutlineKwargs)
            ax.plot(*list(zip(*hiXY)), color=outlineColourFxn(node), **localOutlineKwargs)
        ###############
        branches = [] ## contains branch coordinates
        colours = [] ## contains branch colours

        assert 0.0 <= tipLen <= 1.0, f"Provided tipLen ({tipLen}) must be within interval [0.0, 1.0]."
        fs = np.linspace((1 - tipLen), 1, precision) ## line segments to be plotted with decreasing transparency

        for b in descendants: ## iterate over node's descendants
            if b in done: ## only want branches not yet plotted
                continue

            x, y = b.absoluteTime, b.y
            parX = node.absoluteTime
            coords = [(x - (x - parX) * (f - (1 - tipLen)), y) for f in fs[::-1]]

            z = np.empty((precision - 1, 4))
            rgb = mpl.colors.colorConverter.to_rgb(colourFxn(b))
            z[:,  :3] = rgb
            z[:,-1] = np.append((np.logspace(0, 1, precision - 2) - 1) / 10, 1)

            branches.extend([(c1, c2) for c1, c2 in zip(coords, coords[1:])])
            colours.extend(z)

            done.add(b) ## designate branch as done
        ax.add_collection(LineCollection(branches, color=colours, zorder=1, **localCladeBranchKwargs))

    tree.plot_tree(ax=ax, targetFxn=lambda k: k not in gradientSubtrees or nodeDesignationFxn(k), colourFxn=colourFxn, connectionType='elbow', autoSort=False, zorder=1, **localTreeKwargs)

    return ax


def plot_height_95hpds(ax, tree, targetFxn=None, traitName='height_95%_HPD', width=0.5, lastTipDate=None, **kwargs):
    """
    Plot 95% height HPDs on branches with trait.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw HPD bars.

    tree : :class:`baltic.tree.Tree`
        Tree containing branch HPD annotations.

    targetFxn : callable, optional
        Predicate selecting which branches to annotate.

    traitName : str, default="height_95%_HPD"
        Trait key containing ``[low, high]`` HPD intervals.

    width : float, default=0.5
        Vertical thickness of each HPD bar.

    lastTipDate : float, optional
        Most recent tip date used to convert heights into absolute dates.

    \\*\\*kwargs : dict, optional
        Additional keyword arguments forwarded to
        :class:`matplotlib.patches.Rectangle`.

    **Returns**

    matplotlib.axes.Axes
        The input axes.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="time")
    >>> ll.sort_branches()
    >>> ll.set_absolute_time(2024.0)
    >>> ll.root.traits["height_95%_HPD"] = [1.0, 1.5]
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_height_95hpds(ax, ll, lastTipDate=2024.0)
    <...Axes...>
    """
    from matplotlib.patches import Rectangle

    localKwargs = dict(kwargs)

    if 'fc' not in localKwargs and 'facecolor' not in localKwargs: localKwargs['facecolor'] = 'lightgray'
    if 'ec' not in localKwargs and 'edgecolor' not in localKwargs: localKwargs['edgecolor'] = 'dimgray'
    if 'zorder' not in localKwargs: localKwargs['zorder'] = 0
    if 'alpha' not in localKwargs: localKwargs['alpha'] = 0.4

    if targetFxn is None: targetFxn = lambda k: True
    if lastTipDate is None: lastTipDate = tree.mostRecent

    for k in tree.Objects:
        if targetFxn(k) == False or traitName not in k.traits:
            continue

        x, y = k.absoluteTime, k.y
        lo, hi = [lastTipDate - stat for stat in k.traits[traitName]] ## expect two entries
        barWidth = hi - lo
        barHeight = width ## more intuitive to think of bars as having width, but it'll correspond to height parameter of mpl Rectangle

        ax.add_patch(Rectangle((lo, y - barHeight / 2), width=barWidth, height=barHeight, **localKwargs))

    return ax


def plot_reticulations(ax, tree, excludeFxn=None, colour=None, colourFxn=None, plotSegMatrix=False, segMatrixDist=1.1, segNames=None, segOrder=None, segWidth=1, segHeight=1, **kwargs):
    """
    Add a little matrix at the end of the reassortment network to indicate which segments are reassorting.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw reticulation edges.

    tree : :class:`baltic.tree.Tree`
        Reassortment network containing reticulation branches.

    excludeFxn : callable, optional
        Predicate selecting reticulations to skip.

    colour, colourFxn : optional
        Constant colour or colour function for reticulation edges.

    plotSegMatrix : bool, default=False
        If ``True``, draw a segment matrix next to each reticulation.

    segMatrixDist : float, default=1.1
        Distance multiplier used to place the segment matrix beyond the tree.

    segNames : dict, optional
        Mapping from segment indices to display names.

    segOrder : sequence, optional
        Display order for segment names in the matrix.

    segWidth, segHeight : float, optional
        Dimensions of each segment matrix cell.

    \\*\\*kwargs : dict, optional
        Additional keyword arguments reserved for future reticulation styling.

    **Returns**

    matplotlib.axes.Axes
        The input axes.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> fig, ax = plt.subplots()
    >>> network = bt.make_tree("((A:1.0,#R1:0.5):0.5,(#R1:0.5,B:1.0):0.5);", treeType="time")
    >>> curonia.plot_reticulations(ax, network)  # doctest: +SKIP
    <...Axes...>
    """
    from matplotlib.collections import LineCollection

    if excludeFxn is None: excludeFxn = lambda k: False

    if colour is not None and colourFxn is not None:
        raise ValueError(
            "Cannot specify both colour and colourFxn. Please use only one."
        ) ## should be a warning, since this eventuality is handled in the next line
    if colour is None and colourFxn is None:
        colourFxn = lambda k: "gray"
    elif colourFxn is None:
        colourFxn = lambda k: colour

    if plotSegMatrix == False and segNames is not None: ## check for superfluous parameters
        logger.warning(f"Provided segment names {segNames} will be ignored because plotSegMatrix is set to False.")

    if plotSegMatrix: ## identifies segment numbers in network, checks if names are available for renaming
        import re
        from matplotlib.patches import Rectangle

        segFind = re.compile('^seg([0-9]+)$') ## typical CoalRe formatting of segment names
        segments = []
        for trait in tree.root.traits: ## iterate over root's traits
            match = segFind.match(trait) ## check if trait key is formatted like a CoalRe segment
            if match:
                segments.append(int(match.group(1))) ## remember segment

        if segNames is not None: ## check that provided dicts are the right format
            assert isinstance(segNames, dict), f"segNames should be dict ({type(segNames)} provided) with integers [0, 1, ..., N] as keys mapping trait entries 'seg0', 'seg1', ..., 'segN' in reassortment network to segment names."
            assert all(seg in segNames for seg in segments), f"Could not find names for following segments in segNames: {', '.join(str(seg) for seg in segments if seg not in segNames)}"
            if segOrder is None:
                segOrder = sorted(segNames.values())
            else:
                assert len(segOrder) == len(segNames), f"segOrder has different number of entries ({len(segOrder)}) than segNames ({len(segNames)})"
                assert all(seg in segOrder for seg in segNames.values()), f"Could not find order for following segments in segOrder: {', '.join(str(seg) for seg in segNames.values() if seg not in segOrder)}"

    branches = []
    colours = []

    pointerLine = []
    pointerLineColours = []

    treeEnd = tree.root.absoluteTime + tree.treeHeight * segMatrixDist ## get x coordinate at some position after the tree

    reassortmentCounter = 0 ## count reassortments

    for k in sorted(tree.Objects, key=lambda q: -q.y): ## iterate over all branches from top to bottom along y-axis
        if isinstance(k, Reticulation) and excludeFxn(k) == False: ## is a reassortment edge or excluded
            x, y = k.absoluteTime, k.y ## get reassortment origin coordinate
            xd, yd = k.target.absoluteTime, k.target.y ## get reassortment destination coordinate

            branches.append(((x, y), (xd, yd))) ## add to list of branches

            marker = '^' if yd > y else 'v' ## marker up if reticulation target (destination) is above origin, downward otherwise

            fc = colourFxn(k)

            ax.scatter(xd, yd, s=50, fc='w', ec='none', marker=marker, zorder=10) ## add arrow-like ending of reassortment edge
            ax.scatter(xd, yd, s=120, fc='k', ec='none', marker=marker, zorder=9)

            colours.append('k')

            reassortmentCounter += 1

            if plotSegMatrix:

                pointerLine.append(((x, y), (treeEnd, y)))
                pointerLineColours.append('gray')

                for i, seg in enumerate(segOrder): ## iterate over segments
                    sx = treeEnd + i * segWidth ## find x position, offset by segment index

                    segMatch = [segIdx for segIdx in segments if segNames[segIdx] == seg][-1] ## identify segment in trait dict
                    segInvolved = k.traits[f"seg{segMatch}"] ## check if segment is marked as present
                    fc = 'k' if segInvolved else 'w' ## black if segment traveled along edge, white otherwise

                    ax.add_patch(Rectangle((sx, y - segHeight / 2), width=segWidth, height=segHeight, fc=fc, ec='k', clip_on=False))

                    if i == (len(segOrder) - 1): ## last (horizontally) rectangle, label with number
                        ax.text(sx + segWidth * 1.05, y, f"#{reassortmentCounter}", ha='left', va='center', size=12)
                    if reassortmentCounter == 1: ## first (top-most) reassortment, label segment
                        ax.text(sx + segWidth / 2, y + segHeight, seg, ha='left', va='center', rotation=90, rotation_mode='anchor', size=12)

    ax.add_collection(LineCollection(pointerLine, ls='--', lw=1, color=pointerLineColours, clip_on=False)) ## pointer line that connects end of reticulation to schematic of segment involvement matrix
    ax.add_collection(LineCollection(branches, ls='--', lw=2, color=colours)) ## plot reticulation (originates as normal branch, heads down to destination branch

    return ax


def plot_tree_matrix(treeAx, matrixAx, tree, labelDict, colourDict=None, columnOrder=None, width=1.0, **kwargs):
    """
    Plot a tree alongside a rectangular annotation matrix aligned to its tips.

    **Parameters**

    treeAx : matplotlib.axes.Axes
        Axes used for the tree.
    matrixAx : matplotlib.axes.Axes
        Axes used for the matrix.
    tree : :class:`baltic.tree.Tree`
        Tree providing the tip order.
    labelDict : dict
        Mapping from column name to per-tip labels.
    colourDict : dict, optional
        Mapping from column name to label colours.
    columnOrder : list, optional
        Explicit left-to-right column order.
    width : float, default=1.0
        Width of each matrix column.
    \\*\\*kwargs : dict, optional
        Additional keyword arguments forwarded to the matrix ``PatchCollection``.

    **Returns**

    tuple
        ``(treeAx, matrixAx)``.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="divergence")
    >>> labels = {"clade": {"A": "x", "B": "y", "C": "x"}}
    >>> colours = {"clade": {"x": "tab:blue", "y": "tab:orange"}}
    >>> fig, (tree_ax, matrix_ax) = plt.subplots(1, 2)
    >>> curonia.plot_tree_matrix(tree_ax, matrix_ax, ll, labels, colours)
    (<...Axes...>, <...Axes...>)
    """

    from matplotlib.patches import Rectangle
    from matplotlib.collections import PatchCollection

    tree.plot_tree(treeAx)

    if columnOrder is None:
        columnOrder = sorted(labelDict.keys())
    else:
        assert len(labelDict) == len(columnOrder), f"labelDict has length {len(labelDict)} but columnOrder has length {len(columnOrder)}"
    localKwargs = dict(kwargs)

    if colourDict is not None: ## colourDict was provided
        for col in columnOrder: ## check that column colours are provided
            assert col in colourDict, f"Column {col} not found in colourDict"

    cells = []
    colours = []
    for i, col in enumerate(columnOrder): ## iterate over matrix columns
        x = (i * width)

        for j, taxon in enumerate(tree.get_external()): ## iterate over taxa in tree
            y = taxon.y - 0.5

            if taxon.name in labelDict[col]: ## have label for taxon
                label = labelDict[col][taxon.name]
            else:
                label = '' ## blank label, warn user
                logger.warning(f"labelDict missing taxon {taxon.name} at column {col}")

            if label in colourDict[col]: ## colour matrix if label available
                fc = colourDict[col][label]
            else:
                fc = 'none'
                logger.warning(f"Taxon {taxon.name} label '{label}' not assigned a colour, defaulting to invisible")

            cell = Rectangle((x, y), width=width, height=1.0)
            cells.append(cell)
            colours.append(fc)

    assert 'fc' not in localKwargs and 'facecolor' not in localKwargs, f"Not allowed to set facecolor of matrix cells since they're set via colourDict."
    matrixAx.add_collection(PatchCollection(cells, color=colours, **localKwargs))

    treeAx.set_ylim(0, tree.ySpan + 0.5)
    matrixAx.set_ylim(treeAx.get_ylim())

    matrixStart = 0
    matrixEnd = (len(columnOrder) * width)
    xticks = np.linspace(matrixStart + width/2, matrixEnd - width/2, len(columnOrder))
    matrixAx.set_xticks(xticks)
    matrixAx.set_xticklabels(columnOrder, rotation=90)
    matrixAx.set_yticks([])
    matrixAx.set_yticklabels([])

    matrixAx.set_xlim(matrixStart, matrixEnd)

    return treeAx, matrixAx
##############


def _compute_consensus(alnFile, SNPs=None, validNucleotideFxn=None, alnFmt='fasta'):
    """
    Computes consensus from an alignment file provided.
    Optionally can compute SNP consensus

    This helper is used by :func:`_get_refSeq` and :func:`plot_snp_alignment`.

    **Parameters**

    alnFile : str or file-like
        Alignment source passed to :mod:`Bio.SeqIO`.
    SNPs : list[int], optional
        Alignment columns to summarize. If omitted, summarize the full
        alignment.
    validNucleotideFxn : callable, optional
        Predicate used to filter valid nucleotide symbols before consensus
        counting.
    alnFmt : str, optional
        Alignment format understood by :mod:`Bio.SeqIO`.

    **Returns**

    str
        Consensus sequence. Its length is the alignment length, or ``len(SNPs)``
        when specific columns are requested.

    **Notes**

    Requires ``biopython``, which :mod:`baltic.curonia` imports lazily inside this
    function. It is not a declared ``baltic`` dependency, so install it separately
    (``pip install 'baltic[seq]'``) before calling.

    **Examples**

    Ties are broken by the order sequences appear in the alignment.

    >>> import tempfile
    >>> from baltic import curonia
    >>> fasta = ">A\\nACGTA\\n>B\\nATGTA\\n>C\\nATGTC\\n>D\\nACGTC\\n"
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".fasta") as handle:
    ...     _ = handle.write(fasta)
    ...     _ = handle.flush()
    ...     curonia._compute_consensus(handle.name)
    'ACGTA'
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".fasta") as handle:
    ...     _ = handle.write(fasta)
    ...     _ = handle.flush()
    ...     curonia._compute_consensus(handle.name, SNPs=[1, 4])
    'CA'
    """
    from collections import Counter
    SeqIO = _import_optional("Bio.SeqIO", "biopython", "seq")

    alnDict = SeqIO.to_dict(SeqIO.parse(alnFile, alnFmt))

    if validNucleotideFxn is None: validNucleotideFxn = lambda nt: nt.upper() in ['A','C','T','U','G','-']

    if SNPs is None:
        positions = range(len(alnDict[list(alnDict.keys())[0]])) ## get length of first sequence == alignment length
    else:
        assert isinstance(SNPs, list), f"Parameter SNPs is of type {type(SNPs)}, not list"
        positions = SNPs

    consensus = []
    for i in positions: ## iterate over positions (either range or list of pre-computed variable sites)

        clean_column = [alnDict[seq][i] for seq in alnDict if validNucleotideFxn(alnDict[seq][i].upper())] ## filter to valid nucleotides
        assert len(clean_column) > 0, f"Position {i+1} (1-based indexing) contains no valid nucleotides"
        consensusNt = clean_column[0] if len(set(clean_column)) == 1 else Counter(clean_column).most_common(1)[0][0]

        consensus.append(consensusNt)

    return ''.join(consensus)


def _get_refSeq(refSeq, validNucleotideFxn=None, alnFile=None, alnFmt=None, refSeqFmt=None):
    """
    Retrieve reference sequence - compute consensus from alignment, fetch from alignment file or grab from path.
    Returns sequence as str

    This helper supports :func:`get_variable_aln_sites` and
    :func:`plot_snp_alignment`.

    **Parameters**

    refSeq : str
        Reference selector, either ``"consensus"``, a sequence name present in
        the alignment, or a path to an external reference file.
    validNucleotideFxn : callable, optional
        Predicate used when computing a consensus reference.
    alnFile : str or file-like, optional
        Alignment source used to resolve consensus or named references.
    alnFmt : str, optional
        Alignment format understood by :mod:`Bio.SeqIO`.
    refSeqFmt : str, optional
        Sequence format for an external reference file. Required when *refSeq* is
        a path; ignored (with a warning) otherwise.

    **Returns**

    str
        The reference sequence.

    **Notes**

    Requires ``biopython``, which :mod:`baltic.curonia` imports lazily inside this
    function. It is not a declared ``baltic`` dependency, so install it separately
    (``pip install 'baltic[seq]'``) before calling.

    **Examples**

    >>> import tempfile
    >>> from baltic import curonia
    >>> fasta = ">A\\nACGTA\\n>B\\nATGTA\\n>C\\nATGTC\\n>D\\nACGTC\\n"
    >>> valid = lambda nt: nt.upper() in ["A", "C", "T", "U", "G", "-"]
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".fasta") as handle:
    ...     _ = handle.write(fasta)
    ...     _ = handle.flush()
    ...     curonia._get_refSeq("consensus", validNucleotideFxn=valid, alnFile=handle.name, alnFmt="fasta")
    ...     curonia._get_refSeq("B", alnFile=handle.name, alnFmt="fasta")
    'ACGTA'
    'ATGTA'
    """
    SeqIO = _import_optional("Bio.SeqIO", "biopython", "seq")

    summarySeq = None
    if refSeq == 'consensus': ## compute consensus
        assert alnFile is not None and validNucleotideFxn is not None and alnFmt is not None, f"Computing consensus requires alnFile, alnFmt, validNucleotidesFxn to be set."
        if refSeqFmt:
            logger.warning(f"Using consensus sequence as reference, refSeqFmt parameter ({refSeqFmt}) will be ignored.")
        summarySeq = _compute_consensus(alnFile=alnFile, validNucleotideFxn=validNucleotideFxn, alnFmt=alnFmt)
    elif os.path.exists(refSeq):
        assert refSeqFmt is not None, f"Loading an external reference requires refSeqFmt to be set."
        summarySeq = str(SeqIO.read(refSeq, refSeqFmt).seq)
    else:
        assert alnFmt is not None, f"Identifying a reference in alignment requires alnFmt to be set."
        alnDict = SeqIO.to_dict(SeqIO.parse(alnFile, alnFmt)) ## load sequence
        assert refSeq in alnDict, f"refSeq {refSeq} not found in alignment {alnFile} provided."
        if refSeqFmt:
            logger.warning(f"Using sequence in alnDict as reference, refSeqFmt parameter ({refSeqFmt}) will be ignored.")
        summarySeq = str(alnDict[refSeq].seq) ## grab reference sequence without filtering invalid nucleotides

    if summarySeq is None:
        raise Exception(f"Could not retrieve reference sequence.")

    return summarySeq


def _default_variable_site_selection_fxn(columnDict, validNtFxn, refNt):
    """
    Takes a dict of {seq name: nucleotide}, validNtFxn to identify whether a nucleotide is valid, and nucleotide at reference sequence
    This function identifies whether the column dict contains variable sites (at least 2 unique values) and that the 2nd most common allele is found it at least 2 sequences.

    This is the default selector for :func:`get_variable_aln_sites`.

    **Parameters**

    columnDict : dict[str, str]
        Mapping from sequence name to the nucleotide observed at one alignment
        column.
    validNtFxn : callable
        Predicate used to decide whether a nucleotide should be retained for
        the variability check.
    refNt : str
        Reference nucleotide at the same column. This argument is accepted for
        compatibility with custom selection call signatures.

    **Returns**

    bool
        ``True`` if the column is variable and its second most common valid
        nucleotide occurs in at least two sequences.

    **Examples**

    >>> from baltic import curonia
    >>> valid = lambda nt: nt.upper() in ["A", "C", "T", "U", "G", "-"]
    >>> curonia._default_variable_site_selection_fxn({"s1": "A", "s2": "A", "s3": "G", "s4": "G"}, valid, "A")
    True
    >>> curonia._default_variable_site_selection_fxn({"s1": "A", "s2": "A", "s3": "A", "s4": "G"}, valid, "A")
    False
    >>> curonia._default_variable_site_selection_fxn({"s1": "A", "s2": "A", "s3": "N", "s4": "N"}, valid, "A")
    False
    """
    variable = False
    clean_column = [columnDict[seq] for seq in columnDict if validNtFxn(columnDict[seq])] ## filter to valid nucleotides

    if len(set(clean_column)) >= 2 and Counter(clean_column).most_common()[1][1] >= 2: ## column must be variable AND second most common element is found more than once
        variable = True

    return variable


def get_variable_aln_sites(alnFile, refSeq='consensus', selectionFxn=None, validNucleotideFxn=None, alnFmt='fasta', refSeqFmt=None, trimStart=0, trimEnd=None):
    """
    Takes an alignment file path.
    refSeq is consensus (computed from alignment provided), a specific sequence in the alignment or an external file.
    selectionFxn is a function that takes: a dict of {seq name: nucleotide} at a given alignment column, default: _default_variable_site_selection_fxn that filters column down to valid nucleotides, and nucleotide at reference sequence; default: True for columns where the 2nd most common nt is found in >=2 seqs
    validNucleotideFxn is a function that determines whether a nucleotide is valid (default is nt == A, C, T, U, G or -)
    alnFmt is sequence format of alnFile (default: 'fasta')
    refSeqFmt is sequence format of external reference file (default: 'fasta')
    trimStart, trimEnd is how many positions to ignore at either end of the alnFile
    returns indices of sites that pass selectionFxn

    **Parameters**

    alnFile : str
        Alignment file to scan.

    refSeq : str, optional
        Reference sequence selector.

    selectionFxn : callable, optional
        Function deciding whether a column should be retained.

    validNucleotideFxn : callable, optional
        Function identifying valid nucleotide characters.

    alnFmt : str, optional
        Alignment format understood by :mod:`Bio.SeqIO`.

    refSeqFmt : str, optional
        Sequence format for an external reference file.

    trimStart, trimEnd : int, optional
        Number of positions to ignore at the start and end of the alignment.

    **Returns**

    list[int]
        Zero-based indices of alignment columns that pass *selectionFxn*.

    **Notes**

    Requires ``biopython``, which :mod:`baltic.curonia` imports lazily inside this
    function. It is not a declared ``baltic`` dependency, so install it separately
    (``pip install 'baltic[seq]'``) before calling.

    **Examples**

    The default selector only keeps columns whose second most common nucleotide is
    seen in at least two sequences, so a column that differs in a single sequence is
    not reported.

    >>> from baltic import curonia
    >>> import tempfile
    >>> fasta = '>A\\nACGTA\\n>B\\nATGTA\\n>C\\nATGTC\\n>D\\nACGTC\\n'
    >>> with tempfile.NamedTemporaryFile('w+', suffix='.fasta') as handle:
    ...     _ = handle.write(fasta)
    ...     _ = handle.flush()
    ...     curonia.get_variable_aln_sites(handle.name)
    [1, 4]
    """
    from collections import Counter
    SeqIO = _import_optional("Bio.SeqIO", "biopython", "seq")

    alnDict = SeqIO.to_dict(SeqIO.parse(alnFile, alnFmt)) ## load sequence

    if validNucleotideFxn is None: validNucleotideFxn = lambda nt: nt.upper() in ['A','C','T','U','G','-']

    if selectionFxn is None: selectionFxn = _default_variable_site_selection_fxn

    if trimStart is None: trimStart = 0

    alnLs = [len(seq) for seq in alnDict.values()]
    assert len(set(alnLs)) == 1, f"Sequences in alignment have different lengths implying they're not aligned. Unique sequence lengths in alignment: {set(alnLs)}."
    alnL = alnLs[0] ## all seqs have same length, get first seq length

    if trimEnd is None:
        trimEnd = alnL
    else:
        trimEnd = alnL - trimEnd

    assert refSeq == 'consensus' or refSeq in alnDict or os.path.exists(refSeq), f"refSeq {refSeq} is not 'consensus', a sequence available in alnDict or a recognised path."
    if os.path.exists(refSeq) and refSeqFmt is None: ## external reference without provided format, assume fasta
        refSeqFmt = 'fasta'
    summarySeq = _get_refSeq(refSeq=refSeq, alnFile=alnFile, alnFmt=alnFmt, refSeqFmt=refSeqFmt, validNucleotideFxn=validNucleotideFxn)

    assert len(summarySeq) == alnL, f"External reference sequence length {len(summarySeq)} does not match alignment sequence length"

    columns = [{s: str(alnDict[s].seq)[i] for s in alnDict} for i in range(alnL)] ## extract every column as a {seq: nt} dict
    SNPs = [i for i in range(alnL) if selectionFxn(columns[i], validNucleotideFxn, summarySeq[i]) and trimStart <= i <= trimEnd] ## identify indices that satisfy filterFxn and are within desired range

    return SNPs


def plot_snp_alignment(alnAx, SNPs, alnFile, tree, refSeq='consensus', ntColours=None, textKwargs={},
                       rectangleKwargs={}, treeAx=None, fmtSeqNamesFxn=None, treeKwargs={}, alnFmt='fasta',
                       validNucleotideFxn=None, coding=False, gffFile=None, featType=None, geneName=None, refSeqFmt=None,
                       plotORFs=False, minFeatLen=1000, offsetORFs=0.1):
    """
    takes alnAx axes object where the alignment will be plotted
    SNPs is a list of variable sites to be included (0-indexed)
    alnFile is the alignment file
    tree is the tree, used to sort alignment in tree y-axis order; ## NOTE - should assert that number of sequences matches number of tips in tree
    refSeq is the reference sequence to be used to highlight sequence differences:
    - if 'consensus', then a consensus sequence will be computed from the alignment provided and used as a reference
    - if refSeq is a sequence in the alignment, that sequence becomes the reference
    - if refSeq is a path, it's assumed that an external reference file was provided (must contain a single record!)
    ntColours is a dict that maps every nucleotide state to a colour; note, don't forget ambiguous state (N, K, M, R, etc.) colours if using your own
    textKwargs is a kwargs dict for text labels at changed nucleotides (or reference)
    rectangleKwargs is a kwargs dict for rectangles that represent each nucleotide in each sequence
    treeAx is an axes object for placing a tree; can be None if you don't want the tree plotted
    fmtSeqNamesFxn is a function that takes sequence name from a tree and returns a modified version (e.g. you want to remove extraneous information)
    treeKwargs is a kwargs dict used when plotting a tree (e.g. you want to change branch colours)
    alnFmt is the format of the alignment file (default: 'fasta')
    validNucleotideFxn is a function that filters alignment columns down to valid states; default {A, C, T, U, G, -} are considered as valid
    coding is a Boolean for whether the alignment is coding or not; if a GFF file is provided the features in the file will be used to infer aa changes, otherwise it's assumed the entire alignment is a single coding sequence
    gffFile is a path (or handle) to a GFF file that defines sequence features; ## NOTE - should assert that alignment length equals 'nuc' feature
    featType is a string used for fetching features from the GFF file; if not specified assumed to be 'gene'
    geneName is a string used for getting feature names from the GFF file; if not specified assumed to be 'gene_name'
    refSeqFmt is the format of an external reference file (i.e. if refSeq is a path)
    plotORFs is a Boolean for whether to plot a schematic diagram of the alignment with feature annotations; errors if set to True without a GFF file
    minFeatLen is minimum feature length for adding text to sequence schematic
    offsetORFs is a float that represents a fraction of the tree's y-axis height to be used for positioning GFF file features below the alignment

    **Parameters**

    alnAx : matplotlib.axes.Axes
        Axes on which to draw the alignment.

    SNPs : sequence[int]
        Alignment columns to include.

    alnFile : str
        Alignment file path.

    tree : :class:`baltic.tree.Tree`
        Tree used to order sequences vertically.

    refSeq : str, default="consensus"
        Reference sequence selector.

    ntColours : dict, optional
        Mapping from nucleotide states to colours.

    textKwargs : dict, default={}
        Keyword arguments for nucleotide text labels.

    rectangleKwargs : dict, default={}
        Keyword arguments for alignment rectangles.

    treeAx : matplotlib.axes.Axes, optional
        Optional axes on which to draw the companion tree.

    fmtSeqNamesFxn : callable, optional
        Function used to format sequence names.

    treeKwargs : dict, default={}
        Additional keyword arguments forwarded to :meth:`baltic.tree.Tree.plot_tree`.

    alnFmt : str, default="fasta"
        Alignment format understood by :mod:`Bio.SeqIO`.

    validNucleotideFxn : callable, optional
        Function identifying valid nucleotide characters.

    coding : bool, default=False
        If ``True``, annotate columns in coding-sequence terms.

    gffFile : str, optional
        GFF file describing sequence features.

    featType : str, optional
        Feature type to extract from the GFF file.

    geneName : str, optional
        Feature qualifier used for gene labels.

    refSeqFmt : str, optional
        Format of an external reference file.

    plotORFs : bool, default=False
        If ``True``, draw an ORF schematic below the alignment.

    minFeatLen : int, default=1000
        Minimum feature length required before text is added to the ORF
        schematic.

    offsetORFs : float, default=0.1
        Vertical offset of the ORF schematic as a fraction of tree height.

    **Returns**

    matplotlib.axes.Axes
        The alignment axes (``alnAx``), not the tree axes passed in.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> import baltic as bt
    >>> from baltic import curonia
    >>> ll = bt.make_tree("((A:1.0,B:1.0):1.0,C:1.5);", treeType="divergence")
    >>> SNPs = [10, 25, 40]
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_snp_alignment(ax, SNPs, "alignment.fasta", ll)  # doctest: +SKIP
    <...Axes...>
    """
    from matplotlib.patches import Rectangle
    from matplotlib.collections import PatchCollection, LineCollection
    SeqIO = _import_optional("Bio.SeqIO", "biopython", "seq")

    alnDict = SeqIO.to_dict(SeqIO.parse(alnFile, alnFmt))

    height = 0.95
    width = 1.0
    localTextKwargs = dict(textKwargs)
    localRectangleKwargs = dict(rectangleKwargs)
    localTreeKwargs = dict(treeKwargs)

    if 'color' not in localTextKwargs: localTextKwargs['color'] = 'k'
    if 'size' not in localTextKwargs: localTextKwargs['size'] = 10
    if 'zorder' not in localTextKwargs: localTextKwargs['zorder'] = 100
    if 'ha' not in localTextKwargs and 'horizontalalignment' not in localTextKwargs: localTextKwargs['ha'] = 'center'
    if 'va' not in localTextKwargs and 'verticalalignment' not in localTextKwargs: localTextKwargs['va'] = 'center'

    if ntColours is None: ## default nt colours
        ntColours={'A': '#D0694A', 'C': '#77BEDB', 'T': '#48A365', 'U': '#48A365', 'G': '#E1C72F',
                 '-': 'white', 'N':'dimgrey',
                 'K': 'dimgrey', 'Y': 'dimgrey', 'M': 'dimgrey', 'W': 'dimgrey', 'R': 'dimgrey'}

    ###### check refSeq is valid, grab reference sequence accordingly
    assert refSeq == 'consensus' or refSeq in alnDict or os.path.exists(refSeq), f"refSeq {refSeq} is not 'consensus', a sequence available in alnDict or a recognised path."
    if validNucleotideFxn is None: validNucleotideFxn = lambda nt: nt in ['A','C','T','U','G','-']
    summarySeq = _get_refSeq(refSeq=refSeq, alnFile=alnFile, alnFmt=alnFmt, refSeqFmt=refSeqFmt, validNucleotideFxn=validNucleotideFxn)
    ######
    if gffFile:
        seqFeatures = _load_gff(gffFile)
        if featType is None: featType = 'gene'
        if geneName is None: geneName = 'gene_name'
    else:
        seqFeatures = None
        if coding:
            logger.warning("Alignment is coding but no GFF file provided.")
    ###### compute xtick positions for alignment columns
    window = 3
    storeSite = SNPs[0]
    xticks = []
    cumulativeX = -1
    for i, pos in enumerate(SNPs):
        if storeSite + window < pos: ## next site is beyond window
            cumulativeX += 1 + (pos - storeSite) * 0.0002 ## add a bit of extra space once we're far enough away
        else:
            cumulativeX += 1

        xticks.append(cumulativeX)
        storeSite = pos
    ###########
    patches = []
    patchFaceColours = []
    patchEdgeColours = []

    for k in sorted(tree.get_external(), key = lambda leaf: leaf.y):
        assert k.name in alnDict, f"Tip name {k.name} not present in alnDict."

        y = k.y - 0.5

        for i, pos in enumerate(SNPs):
            x = xticks[i]

            curNt = str(alnDict[k.name][pos]).upper() ## grab current sequence's nt
            refNt = summarySeq[pos] ## grab consensus (at SNP index) or reference sequence nucleotide (at entire seq index)

            nt_block = Rectangle((x, y), width = width, height = height)

            if refNt != curNt: ## not matching with reference sequence - highlight, add text
                fc = ntColours[curNt]
                ec = 'w'
                alnAx.text(x + 0.5, y + 0.5, curNt, **localTextKwargs)
            elif refNt == '-': ## reference sequence has a gap - there's insertions elsewhere, so no marker
                fc = 'none' ## invisible block
                ec = 'none'
            else: ## match with reference/consensus
                fc = 'lightgray'
                ec = 'none'
                if k.name == refSeq: ## add text for reference seq
                    alnAx.text(x + 0.5, y + 0.5, curNt, **localTextKwargs)

            patches.append(nt_block)
            patchFaceColours.append(fc)
            patchEdgeColours.append(ec)

        if refSeq in alnDict and refSeq == k.name:
            alnAx.add_patch(Rectangle((0, k.y - height/2), width=max(xticks) + width, height=height, facecolor='none', edgecolor='k', lw=1, zorder=10000, clip_on=False)) ## outline reference

    ###### plot consensus or external reference sequence if provided underneath alignment
    if refSeq == 'consensus' or os.path.exists(refSeq):
        y = -1
        for i, pos in enumerate(SNPs):
            x = i
            nt_block = Rectangle((xticks[i], y), width = width, height = height)

            alnAx.text(xticks[i] + 0.5, y + 0.5, summarySeq[pos].upper(), color = 'k', size = 10, ha = 'center', va = 'center')

            patches.append(nt_block)
            patchFaceColours.append('lightgray')
            patchEdgeColours.append(ec)

        alnAx.add_patch(Rectangle((0, y), width=max(xticks) + width, height=height, facecolor='none', edgecolor='k', lw=1, zorder=10000, clip_on=False)) ## outline reference
    ############ dump all rectangles, adjust axes
    alnAx.add_collection(PatchCollection(patches, facecolors = patchFaceColours, edgecolors = patchEdgeColours))

    ######
    alnAx.xaxis.tick_top()
    alnAx.set_xticks([x + width/2 for x in xticks])

    xTickLabels = []

    for i, pos in enumerate(SNPs):
        if coding:
            fmtPosition = _format_coding_aln_column(site=pos, alnDict=alnDict, referenceSeq=summarySeq, seqFeatures=seqFeatures, featType=featType)
        else:
            fmtPosition = pos + 1 ## convert to 1-indexed

        xTickLabels.append(fmtPosition)

    if len(xTickLabels) == 0:
        logger.warning("No x-axis tick labels were generated for the SNP alignment.")
    alnAx.set_xticklabels(xTickLabels, rotation = 90)
    alnAx.tick_params(size = 0)

    alnBottom = -1 if (refSeq == 'consensus' or os.path.exists(refSeq)) else 0
    ######## plotting representative sequence features
    if plotORFs:

        # adjust x-axis shoulder position
        repulsionStrength = 0.01
        xs = np.array(xticks, float)
        for _ in range(12):  # 10 iterations of simple repulsion
            diffs = xs[:,None] - xs[None,:]
            xs += repulsionStrength * np.tanh(1 / (diffs + 1e-6)).sum(axis=1)

        spread = dict(zip(SNPs, xs))
        ###

        assert gffFile, f"Must provide gffFile for plotting ORFs."
        ORFwidth = min([tree.ySpan * 0.05, 1])
        ORFwidth = max([ORFwidth, tree.ySpan * 0.05])
        rescaleORFs = len(summarySeq) / (max(xticks) + width)
        offsetOrfY = tree.ySpan * offsetORFs ## y-axis coordinate where genome sits, offset by a fraction of tree length
        maxORFheight = plot_seq_features(alnAx, gffFile=gffFile, xy=(0, -offsetOrfY), width=ORFwidth, rescale=rescaleORFs, geneName='gene_name', minFeatLen=minFeatLen)
        alnAx.eventplot([i / rescaleORFs for i in SNPs], lineoffsets=-offsetOrfY, linelengths=ORFwidth*0.4, color='k', clip_on=False)
        yBottom = alnBottom - offsetOrfY - maxORFheight - ORFwidth * 0.5 ## adjust bottom to show ORFs starting for bottom of alignment

        connections = []
        for i, pos in enumerate(SNPs):
            shoulder_x = spread[pos] #/ rescaleORFs
            connections.append(((xticks[i] + width / 2, alnBottom), ## bottom middle of alignment column
                                (shoulder_x + width / 2, alnBottom - offsetOrfY * 0.3 + ORFwidth * 0.2), ## retain x position, move halfway down y-axis
                                (pos / rescaleORFs, -offsetOrfY + ORFwidth * 0.2))) ## connect to sequence position

        alnAx.add_collection(LineCollection(connections, color='gray', lw=0.5, clip_on=False))
        if coding == False:
            logger.warning(f"plotORFs == True, but coding == False; Alignment columns will not be formatted with amino acid changes to ORFs.")
    else: ## not plotting ORFs, bottom of plot is where alignment ends
        yBottom = alnBottom
    ###### tree part
    if treeAx:
        tree.plot_tree(treeAx, autoSort=False, **localTreeKwargs)

        for k in tree.get_external():
            treeAx.plot([k.x, tree.treeHeight * 1.01], [k.y, k.y], color = 'gray', ls = '--', lw = 0.5)

        treeAx.xaxis.tick_top()
        treeAx.tick_params(rotation=90)
        treeAx.set_xlim(-tree.treeHeight * 0.01, max(tree.get_parameter_list('x')) * 1.01)
        treeAx.set_ylim(yBottom - 0.05, tree.ySpan + 0.05)

        from baltic.bt_utils import clean_axes
        clean_axes(treeAx, hideSpines = ['bottom', 'left', 'right'], removeTickLabels='y')
    #######
    if fmtSeqNamesFxn is None: fmtSeqNamesFxn = lambda k: f"{k.name}"
    yticks = [k.y for k in tree.get_external()]
    yTickLabels = [fmtSeqNamesFxn(k) for k in tree.get_external()]

    if refSeq == 'consensus':
        yticks.insert(0, -height/2)
        yTickLabels.insert(0, 'consensus sequence')
    elif os.path.exists(refSeq):
        yticks.insert(0, -height/2)
        yTickLabels.insert(0, 'reference sequence')

    alnAx.yaxis.tick_right()
    alnAx.set_yticks(yticks)
    alnAx.set_yticklabels(yTickLabels)
    #######

    alnAx.set_ylim(yBottom - 0.05, tree.ySpan + 0.05)
    alnAx.set_xlim(-0.1, max(xticks) + width + 0.05)
    [alnAx.spines[loc].set_visible(False) for loc in alnAx.spines]

    return alnAx


def _identify_gene(site, seqFeatures, featType, geneName):
    """
    Identifies which feature (if any) a given sequence position is in and the index of where the feature begins.
    If sequence position is within a feature, returns feature name and its starting position; otherwise returns None, None
    Site is 0-indexed position in alignment.
    seqFeatures is a list of Biopython seq features (assumed loaded from a GFF file earlier)
    featType and geneName are the feature type and feature key for extraction from GFF file

    This helper supports :func:`_format_coding_aln_column`.

    **Parameters**

    site : int
        Zero-indexed alignment column to annotate.
    seqFeatures : sequence
        Sequence features loaded from a GFF annotation.
    featType : str
        Feature type to match when scanning the annotation.
    geneName : str
        Qualifier key used to recover a human-readable gene label.

    **Returns**

    list[tuple[str, int]]
        One ``(name, offset)`` pair per overlapping feature, where ``offset`` is
        the site's zero-based position within that feature. Empty if the site
        falls outside every feature of type *featType*.

    **Examples**

    Features come from :func:`_load_gff`, whose spans are half-open and
    zero-based, so a GFF gene at 1-6 covers sites 0 to 5.

    >>> import tempfile
    >>> from baltic import curonia
    >>> gff = "##gff-version 3\\nref\\t.\\tgene\\t1\\t6\\t.\\t+\\t.\\tgene_name=orf1\\nref\\t.\\tgene\\t7\\t12\\t.\\t+\\t.\\tgene_name=orf2\\n"
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".gff") as handle:
    ...     _ = handle.write(gff)
    ...     _ = handle.flush()
    ...     features = curonia._load_gff(handle.name)
    >>> curonia._identify_gene(0, features, "gene", "gene_name")
    [('orf1', 0)]
    >>> curonia._identify_gene(7, features, "gene", "gene_name")
    [('orf2', 1)]
    >>> curonia._identify_gene(99, features, "gene", "gene_name")
    []
    """
    hits = []

    for feat in seqFeatures:
        start = int(feat.location.start)
        end   = int(feat.location.end)

        if start <= site < end and feat.type == featType:
            name = feat.qualifiers.get(geneName, ['?'])[0]
            geneStart = site - start
            hits.append((name, geneStart))

    return hits   # may be empty, 1, or many


def _format_coding_aln_column(site, alnDict, referenceSeq, seqFeatures=None, featType='gene', geneName='gene_name'):
    """
    site: 0-indexed alignment column
    alnDict: {name: SeqRecord} dict
    referenceSeq: str (same length as alignment)
    seqFeatures: optional list of SeqFeatures from GFF
    featType and geneName are the feature type (default 'gene') and feature key (default 'gene_name') for extraction from GFF file
    returns the label for a given alignment column, e.g.:
    - "1410 nt" if site was outside of a coding feature
    - "23012 nt S: E484K (A) / E484A (C)" for a site that changes the amino acid sequence (lists all aa variants and nucleotide change associated with each outcome)
    - "24853 nt S: 1097 aa" for a site that's within a coding feature but the mutation is synonymous

    This helper is used by :func:`plot_snp_alignment`.

    **Parameters**

    site : int
        Zero-indexed alignment column to describe.
    alnDict : dict[str, Bio.SeqRecord.SeqRecord]
        Alignment records keyed by sequence name.
    referenceSeq : str
        Reference sequence string with the same length as the alignment.
    seqFeatures : sequence, optional
        Sequence features loaded from a GFF annotation.
    featType : str, optional
        Feature type to match when resolving coding annotations.
    geneName : str, optional
        Qualifier key used to recover feature names from the annotation.

    **Returns**

    str
        Label for the column. Without an overlapping feature this is just the
        1-based site; otherwise the gene and either its amino-acid changes or
        the amino-acid position when every change is synonymous.

    **Notes**

    Requires ``biopython``, which :mod:`baltic.curonia` imports lazily inside this
    function. It is not a declared ``baltic`` dependency, so install it separately
    (``pip install 'baltic[seq]'``) before calling.

    **Examples**

    Site 3 changes codon ``AAA`` to ``TAA`` in one sequence, a stop; site 4 is
    synonymous; site 3 without an annotation is reported as position only.

    >>> import tempfile
    >>> from Bio import SeqIO
    >>> from baltic import curonia
    >>> gff = "##gff-version 3\\nref\\t.\\tgene\\t1\\t6\\t.\\t+\\t.\\tgene_name=orf1\\n"
    >>> aln = ">A\\nATGAAACCCGGG\\n>B\\nATGAAGCCCGGG\\n>C\\nATGTAACCCGGG\\n"
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".gff") as gffHandle:
    ...     _ = gffHandle.write(gff)
    ...     _ = gffHandle.flush()
    ...     features = curonia._load_gff(gffHandle.name)
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".fasta") as alnHandle:
    ...     _ = alnHandle.write(aln)
    ...     _ = alnHandle.flush()
    ...     alnDict = SeqIO.to_dict(SeqIO.parse(alnHandle.name, "fasta"))
    >>> reference = str(alnDict["A"].seq)
    >>> curonia._format_coding_aln_column(3, alnDict, reference, seqFeatures=features)
    '4 nt orf1: K2* (T)'
    >>> curonia._format_coding_aln_column(4, alnDict, reference, seqFeatures=features)
    '5 nt orf1: 2 aa'
    >>> curonia._format_coding_aln_column(3, alnDict, reference)
    '4 nt'
    """
    Seq = _import_optional("Bio.Seq", "biopython", "seq").Seq

    # Identify all overlapping ORFs
    hits = []
    if seqFeatures is not None:
        hits = _identify_gene(site, seqFeatures, featType, geneName)

    # Outside coding — no ORF overlaps
    if not hits:
        return f"{site + 1} nt"

    annotations = []

    for gene, geneStart in hits:

        # Compute codon position within this ORF
        aaSite   = geneStart // 3
        codonPos = geneStart % 3
        codonStart = site - codonPos

        refCodon = referenceSeq[codonStart: codonStart + 3].upper()

        if len(refCodon) != 3:
            annotations.append(f"{gene}: {site+1} nt")
            continue

        aaRef = "-" if refCodon == "---" else str(Seq(refCodon).translate())

        # Collect codons from all sequences
        allCodons = [
            str(alnDict[name].seq[codonStart: codonStart + 3]).upper()
            for name in alnDict
        ]
        varCodons = {c for c in allCodons if len(c) == 3 and c[codonPos] != refCodon[codonPos]}

        fmtAAsite = aaSite + 1
        aaChanges = {}

        for altCodon in varCodons:
            altNt = altCodon[codonPos]

            if 0 < altCodon.count("-") < 3: ## 1 or 2 gaps in codon - frameshift
                aaNew = "frmShft"
            elif altCodon == "---":
                aaNew = "-"
            else:
                aaNew = str(Seq(altCodon).translate())

            if aaNew == "X":
                continue

            fmtRefAA = r"$\Delta$" if aaRef == "-" else aaRef
            fmtNewAA = r"$\Delta$" if aaNew == "-" else aaNew

            if fmtRefAA == fmtNewAA:
                continue

            key = (fmtRefAA, fmtAAsite, fmtNewAA)
            aaChanges.setdefault(key, set()).add(altNt)

        if aaChanges:
            effects = " / ".join(
                f"{ref}{pos}{new} ({','.join(sorted(ntSet))})"
                for (ref, pos, new), ntSet in sorted(aaChanges.items())
            )
        else:
            effects = f"{fmtAAsite} aa"  # synonymous

        annotations.append(f"{gene}: {effects}")

    # Combine ORF annotations, separated by " | "
    return f"{site + 1} nt " + " | ".join(annotations)


def _load_gff(gffFile):
    """
    Loads and returns features from a GFF file.

    The returned features are consumed by :func:`plot_seq_features`.

    **Parameters**

    gffFile : str or file-like
        GFF source containing sequence feature annotations.

    **Returns**

    list
        Biopython ``SeqFeature`` objects from every record in the file. Their
        locations are zero-based and half-open, unlike the 1-based inclusive
        coordinates written in the GFF itself.

    **Notes**

    Requires ``BCBio-GFF`` (which itself pulls in ``biopython``), imported lazily
    inside this function. Neither is a declared ``baltic`` dependency, so install
    them separately (``pip install 'baltic[seq]'``) before calling.

    **Examples**

    >>> import tempfile
    >>> from baltic import curonia
    >>> gff = "##gff-version 3\\nref\\t.\\tgene\\t1\\t6\\t.\\t+\\t.\\tgene_name=orf1\\nref\\t.\\tgene\\t7\\t12\\t.\\t+\\t.\\tgene_name=orf2\\n"
    >>> with tempfile.NamedTemporaryFile("w+", suffix=".gff") as handle:
    ...     _ = handle.write(gff)
    ...     _ = handle.flush()
    ...     features = curonia._load_gff(handle.name)
    >>> [feature.qualifiers.get("gene_name", ["?"])[0] for feature in features]
    ['orf1', 'orf2']
    >>> sorted((int(feature.location.start), int(feature.location.end)) for feature in features)
    [(0, 6), (6, 12)]
    """
    GFF = _import_optional("BCBio.GFF", "bcbio-gff", "seq")

    handle = open(gffFile, 'r') if isinstance(gffFile, str) else gffFile

    features = []
    for rec in GFF.parse(gffFile):
        features.extend(rec.features)

    return features


def _assign_tracks(features):
    """
    Assign minimal y-level tracks to features such that overlapping CDSs
    do not share a track.

    Features are placed greedily in order of start coordinate; each goes on the
    first existing track it does not overlap, otherwise a new track is opened.

    This helper supports :func:`plot_seq_features`.

    **Parameters**

    features : list[tuple]
        Tuples ``(feature, start, end)``; ``feature`` is carried along untouched.

    **Returns**

    dict[int, int]
        Mapping from each feature's index in ``features`` to its track index
        (``0`` is the first track).

    **Examples**

    >>> from baltic.curonia import _assign_tracks
    >>> _assign_tracks([("geneA", 0, 10), ("geneB", 5, 15), ("geneC", 12, 20)])
    {0: 0, 1: 1, 2: 0}
    """
    # Give each feature a stable index
    indexed = [(i, feat, start, end) for i, (feat, start, end) in enumerate(features)]
    # Sort by start coordinate
    indexed.sort(key=lambda x: x[2])

    tracks = []   # list of lists of (start,end)
    assignment = {}

    for idx, feat, start, end in indexed:
        placed = False

        # Try existing tracks
        for t_idx, intervals in enumerate(tracks):
            if all(end <= s or start >= e for (s, e) in intervals):
                intervals.append((start, end))
                assignment[idx] = t_idx
                placed = True
                break

        if not placed:
            tracks.append([(start, end)])
            assignment[idx] = len(tracks) - 1

    return assignment


def plot_seq_features(ax, gffFile, xy=None, rescale=None, width=None, geneName='gene_name', arrowKwargsFxn=None, textArgsFxn=None, textKwargsFxn=None, minFeatLen=1000):
    """
    Takes axes and GFF file and plots arrows
    xy is position where annotations start
    rescale is a parameter that controls the length of annotation - if aln is 100nt long, rescale set to 100.0 will plot all annotations within interval [0.0, 1.0]
    geneName is the field name of a feature in the GFF file
    arrowKwargsFxn is a function that accepts the name of a feature (e.g. "ORF1a", "S", etc.) and creates a kwargs dict to be used when plotting feature arrows
    textKwargsFxn is a function that accepts the name of a feature (e.g. "ORF1a", "S", etc.) and returns a kwargs dict to be used to modify text that's plotted
    textArgsFxn is a function that accepts the name of a feature (e.g. "ORF1a", "S", etc.) and returns an args dict to be used for adding text
    minFeatLen is a threshold for adding text to features - no text is plotted for features less than this length

    This helper is commonly paired with :func:`plot_snp_alignment`.

    **Parameters**

    ax : matplotlib.axes.Axes
        Axes on which to draw sequence features.

    gffFile : str
        GFF file containing the feature annotations.

    xy : tuple[float, float], optional
        Origin of the feature schematic.

    rescale : float, optional
        Scaling factor applied to feature coordinates.

    width : float, optional
        Arrow width used for feature glyphs.

    geneName : str, default="gene_name"
        Feature qualifier used for gene labels.

    arrowKwargsFxn : callable, optional
        Function returning keyword arguments for each arrow.

    textArgsFxn : callable, optional
        Function returning positional text arguments for each label.

    textKwargsFxn : callable, optional
        Function returning keyword arguments for each label.

    minFeatLen : int, default=1000
        Minimum feature length required before a label is drawn.

    **Returns**

    float
        The greatest track height used, so a caller can size the axes to fit the
        annotation rows. This is a number, not an axes object.

    **Examples**

    >>> import matplotlib.pyplot as plt
    >>> from baltic import curonia
    >>> fig, ax = plt.subplots()
    >>> curonia.plot_seq_features(ax, "reference.gff", xy=(0, 0), rescale=1000.0)  # doctest: +SKIP
    <...Axes...>
    """
    from matplotlib.patches import FancyArrow

    if xy is None: xy = (0, 0)
    if rescale is None: rescale = 1.0
    if width is None: width = 1.0

    start_x, start_y = xy

    features = _load_gff(gffFile) ## load GFF annotations

    cds_intervals = []
    for feat in features:
        start = int(feat.location.start)
        end = int(feat.location.end)
        cds_intervals.append((feat, start, end))

    track_assignment = _assign_tracks(cds_intervals) ## position ORFs so they don't overlap

    ys = []
    for i, (feat, start, end) in enumerate(cds_intervals):

        rescaled_start = start / rescale
        rescaled_end = end / rescale

        name = feat.qualifiers.get(geneName, ['?'])[0]
        track = -track_assignment[i]

        length = end - start
        rescaled_length = length / rescale

        head_length = 300 if length > 300 else max(20, int(length * 0.3))
        rescaled_head_length = head_length / rescale

        y = start_y - width * 0.1 + (track * width)
        ys.append(y)
        if name == 'nuc':
            # Genome backbone on track 0
            ax.plot([start_x + rescaled_start, start_x + rescaled_end], [start_y, start_y], color='k', lw=3, zorder=0, clip_on=False)
            ax.text(start_x + rescaled_end * 1.01, start_y, f"{end}", ha='left', va='center', color='k', clip_on=False)
            continue

        ##############
        defaultArrowKwargs = {'width': width, 'head_width': width, 'head_length': rescaled_head_length,
                              'length_includes_head': True, 'facecolor': 'lightgray', 'edgecolor': 'k',
                              'zorder': 10}

        localArrowKwargs = dict(defaultArrowKwargs) ## copy defaults

        if arrowKwargsFxn is not None:
            arrowFxnDict = arrowKwargsFxn(name) ## grab dict returned by function
            if 'fc' in arrowFxnDict: arrowFxnDict['facecolor'] = arrowFxnDict['fc']; arrowFxnDict.pop('fc')
            if 'ec' in arrowFxnDict: arrowFxnDict['edgecolor'] = arrowFxnDict['ec']; arrowFxnDict.pop('ec')

            for key in arrowFxnDict: ## overwrite values
                localArrowKwargs[key] = arrowFxnDict[key]

        arrow = FancyArrow(x = start_x + rescaled_start, y = y,
                           dx = rescaled_length, dy = 0, **localArrowKwargs)
        ax.add_patch(arrow)
        ###############
        defaultTextArgs = {'x': start_x + rescaled_start + rescaled_length/2, 'y': y , 's': name}
        localTextArgs = dict(defaultTextArgs)

        if textArgsFxn is not None:
            textFxnDict = textArgsFxn(name) ## grab dict returned by function
            if 'fc' in textFxnDict: textFxnDict['facecolor'] = textFxnDict['fc']; textFxnDict.pop('fc')
            if 'ec' in textFxnDict: textFxnDict['edgecolor'] = textFxnDict['ec']; textFxnDict.pop('ec')

            for key in textFxnDict: ## overwrite values
                localTextArgs[key] = textFxnDict[key]
        #############
        defaultTextKwargs = {'ha': 'center', 'va': 'center', 'zorder': 100, 'rotation': 0, 'rotation_mode': 'anchor'}
        localTextKwargs = dict(defaultTextKwargs)

        if textKwargsFxn is not None:
            textFxnDict = textKwargsFxn(name) ## grab dict returned by function
            if 'fc' in textFxnDict: textFxnDict['facecolor'] = textFxnDict['fc']; textFxnDict.pop('fc')
            if 'ec' in textFxnDict: textFxnDict['edgecolor'] = textFxnDict['ec']; textFxnDict.pop('ec')

            for key in textFxnDict: ## overwrite values
                localTextKwargs[key] = textFxnDict[key]

        if minFeatLen <= length:
            ax.text(**localTextArgs, **localTextKwargs)

    maxHeight = abs(min(ys) - start_y)

    return maxHeight
