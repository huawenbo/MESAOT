"""MESA-OT with dispersion-supported PPI coordination."""

import numpy as np

from .network import network_terms, row_mean, row_variance


def _bounded(cost, variance):
    total = cost + variance
    return variance * np.divide(cost, total, out=np.zeros_like(total), where=total > 0)


def _directional(shift, residual):
    return np.minimum(np.maximum(shift * residual, 0), shift**2)


def _local_reference(coordinate, degrees):
    reference = np.empty_like(coordinate)
    reference[0], reference[-1] = coordinate[1], coordinate[-2]
    left, right = degrees[:-2, None], degrees[2:, None]
    reference[1:-1] = (left * coordinate[:-2] + right * coordinate[2:]) / (left + right)
    return reference


def _marginal_scores(means, variances, degrees, location_weight):
    healthy_var, disease_vars = variances[0], variances[1:]
    healthy_sd, disease_sd = np.sqrt(healthy_var), np.sqrt(disease_vars)
    sd_shift = disease_sd - healthy_sd
    other_count = len(means) - 1
    global_mean = (means.sum(axis=0) - means) / other_count
    global_var = np.maximum((disease_vars.sum(axis=0) - disease_vars) / other_count, 0)
    global_mean_shift = means - global_mean
    global_sd_shift = disease_sd - np.sqrt(global_var)

    global_direction = _directional(sd_shift, global_sd_shift) + location_weight * _bounded(
        _directional(means, global_mean_shift), healthy_var
    )
    healthy_cost = sd_shift**2 + location_weight * _bounded(means**2, healthy_var)
    global_cost = global_sd_shift**2 + location_weight * _bounded(global_mean_shift**2, global_var)
    joint_cost = 2 * _bounded(healthy_cost, global_cost)

    local_mean = _local_reference(means, degrees)
    local_sd = _local_reference(disease_sd, degrees)
    local_direction = _directional(sd_shift, disease_sd - local_sd) + location_weight * _bounded(
        _directional(means, means - local_mean), healthy_var
    )
    return 0.25 * global_direction + 0.25 * joint_cost + 0.5 * local_direction


def score(values, groups, edges):
    """Return a disease-stage-by-gene contribution matrix.

    ``values`` is genes by samples. ``groups`` partitions the sample indices
    into a healthy group followed by at least two ordered disease stages.
    ``edges`` is (rows, columns, weights), with one entry per undirected PPI
    edge and confidence in (0, 1]. Sum the result across genes for stage scores.
    """
    values = np.asarray(values, dtype=float)
    groups = [np.asarray(group) for group in groups]
    if values.ndim != 2 or not values.size or not np.isfinite(values).all():
        raise ValueError("Expression must be a nonempty, finite genes-by-samples matrix")
    if len(groups) < 3 or any(g.ndim != 1 or g.size < 2 or g.dtype.kind not in "iu" for g in groups):
        raise ValueError("Provide healthy and at least two disease groups with two or more samples each")
    if not np.array_equal(np.sort(np.concatenate(groups)), np.arange(values.shape[1])):
        raise ValueError("Group indices must partition all sample columns")

    centered = values - row_mean(values[:, groups[0]])[:, None]
    variances = np.stack([row_variance(centered[:, group]) for group in groups])
    means = np.stack([row_mean(centered[:, group]) for group in groups[1:]])
    degrees = np.array([len(group) - 1 for group in groups[1:]])
    core = _marginal_scores(means, variances, degrees, location_weight=0.5)
    dispersion = _marginal_scores(means, variances, degrees, location_weight=0)

    sd_displacement = (np.sqrt(variances[1:]) - np.sqrt(variances[0]))**2
    query, coordination = network_terms(values, centered, groups, edges, sd_displacement)
    query /= (len(groups[0]) + 1)**2
    coordination /= 3 * np.sqrt(3) / 4
    return core * (1 + query) + dispersion * coordination
