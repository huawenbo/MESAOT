"""Healthy-reference query response and stage coordination on a PPI graph."""

import numpy as np


def row_mean(values):
    mean = values.mean(axis=1)
    same = np.all(values == values[:, :1], axis=1)
    mean[same] = values[same, 0]
    return mean


def row_variance(values):
    variance = values.var(axis=1, ddof=1)
    variance[np.all(values == values[:, :1], axis=1)] = 0
    return variance


def _edge_sum(rows, cols, weights, n_genes):
    return np.bincount(rows, weights=weights, minlength=n_genes) + np.bincount(
        cols, weights=weights, minlength=n_genes
    )


def network_terms(values, centered, groups, edges, sd_displacement):
    rows, cols, weights = (np.asarray(item) for item in edges)
    n_genes = len(values)
    if (rows.shape != cols.shape or rows.shape != weights.shape or rows.ndim != 1
            or rows.dtype.kind not in "iu" or cols.dtype.kind not in "iu"
            or np.any(rows == cols) or np.any(rows < 0) or np.any(rows >= n_genes)
            or np.any(cols < 0) or np.any(cols >= n_genes)
            or not np.all((weights > 0) & (weights <= 1))):
        raise ValueError("Provide aligned PPI edge indices and confidence weights in (0, 1]")
    rows, cols = rows.astype(np.intp, copy=False), cols.astype(np.intp, copy=False)
    key = np.minimum(rows, cols) * n_genes + np.maximum(rows, cols)
    if np.any(key[1:] <= key[:-1]) and np.unique(key).size != key.size:
        raise ValueError("Each undirected PPI edge must occur once")

    strength = _edge_sum(rows, cols, weights, n_genes)
    inverse_strength = np.divide(1, strength, out=np.zeros_like(strength), where=strength > 0)
    controls = centered[:, groups[0]]
    epsilon = 1 / (len(groups[0]) + 1)
    variance = np.mean(controls**2, axis=1)
    mixed_variance = (1 - epsilon) * variance[:, None] + epsilon * (1 - epsilon) * centered**2

    unit_rows, stage_sd = [], []
    for group in groups:
        stage = values[:, group]
        stage = stage - row_mean(stage)[:, None]
        norm = np.sqrt(np.einsum("ij,ij->i", stage, stage))
        unit_rows.append(np.divide(stage, norm[:, None], out=np.zeros_like(stage), where=norm[:, None] > 0))
        stage_sd.append(norm / np.sqrt(len(group) - 1))

    query_mean = np.zeros_like(sd_displacement)
    query_sd = np.zeros_like(sd_displacement)
    rewiring = np.zeros_like(sd_displacement)
    gain = np.zeros_like(sd_displacement)
    block_size = 1024
    for start in range(0, len(weights), block_size):
        block = slice(start, start + block_size)
        left, right, weight = rows[block], cols[block], weights[block]

        cov = np.einsum("ij,ij->i", controls[left], controls[right]) / controls.shape[1]
        norm = np.sqrt(variance[left] * variance[right])
        r0 = np.divide(cov, norm, out=np.zeros_like(cov), where=norm > 0)
        mixed_cov = (1 - epsilon) * cov[:, None] + epsilon * (1 - epsilon) * centered[left] * centered[right]
        mixed_norm = np.sqrt(mixed_variance[left] * mixed_variance[right])
        r1 = np.divide(mixed_cov, mixed_norm, out=np.zeros_like(mixed_cov), where=mixed_norm > 0)
        base = np.clip(weight * r0, -1, 1)[:, None]
        mixed = np.clip(weight[:, None] * r1, -1, 1)
        for sign in (1, -1):
            response = (np.sqrt(1 + sign * mixed) - np.sqrt(1 + sign * base)) / epsilon
            normal_response = response[:, groups[0]]
            normal_mean = row_mean(normal_response)
            normal_sd = np.sqrt(row_variance(normal_response))
            for index, group in enumerate(groups[1:]):
                stage_response = response[:, group]
                mean_shift = (row_mean(stage_response) - normal_mean)**2
                sd_shift = (np.sqrt(row_variance(stage_response)) - normal_sd)**2
                query_mean[index] += _edge_sum(left, right, weight * mean_shift, n_genes)
                query_sd[index] += _edge_sum(left, right, weight * sd_shift, n_genes)

        correlations = [np.clip(np.einsum("ij,ij->i", stage[left], stage[right]), -1, 1) for stage in unit_rows]
        healthy_r = correlations[0]
        for index, r in enumerate(correlations[1:]):
            rewiring[index] += _edge_sum(left, right, weight * (r - healthy_r)**2, n_genes)
            gain[index] += _edge_sum(left, right, weight * np.maximum(r**2 - healthy_r**2, 0), n_genes)

    query = np.minimum(query_mean, query_sd) * (0.5 * inverse_strength)
    raw_coordination = np.sqrt((rewiring * inverse_strength) * (gain * inverse_strength))
    # The original network score carries the stage-centered SD displacement.
    # Recover its coordination weight using the healthy-centered displacement.
    raw_displacement = (np.stack(stage_sd[1:]) - stage_sd[0])**2
    coordination = np.divide(raw_displacement * raw_coordination, sd_displacement,
                             out=np.zeros_like(sd_displacement), where=sd_displacement > 0)
    return query, coordination
