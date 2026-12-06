"""Prepare or load ordered expression and its aligned PPI."""

import numpy as np
import pandas as pd
from scipy import sparse


def _read_ppi(path, mapping=None):
    if path.suffix == ".npz":
        return sparse.load_npz(path).tocsr().astype(float)

    matrix = np.load(path, mmap_mode="r")
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("The PPI matrix must be square")
    if mapping is None:
        blocks = (matrix[start:start + 256] for start in range(0, len(matrix), 256))
    else:
        # Read the database in row order, then restore the expression order.
        order = np.argsort(mapping)
        database_rows = mapping[order]
        starts = np.arange(0, len(matrix) + 256, 256)
        offsets = np.searchsorted(database_rows, starts)
        blocks = (
            matrix[start:stop].copy()[database_rows[left:right] - start][:, database_rows]
            for start, stop, left, right in zip(starts[:-1], starts[1:], offsets[:-1], offsets[1:])
            if left < right
        )
    graph = sparse.vstack([sparse.csr_matrix(block, dtype=float) for block in blocks], format="csr")
    if mapping is not None:
        expression_order = np.argsort(order)
        graph = graph[expression_order, :][:, expression_order]
        graph.sort_indices()
    return graph


def _graph_edges(graph, n_genes):
    if graph.shape != (n_genes, n_genes):
        raise ValueError("PPI dimensions must match the processed expression rows")
    graph = (graph + graph.T) * 0.5
    edges = sparse.triu(graph, k=1, format="coo")
    if not edges.nnz:
        raise ValueError("The aligned PPI contains no off-diagonal edges")
    return edges.row, edges.col, edges.data


def _ppi_directory(root, species):
    if not species:
        raise ValueError("Specify --species to select the PPI database directory")
    return root / "PPI" / species


def _prepare_panel(expression_path, ppi_dir, ppi_level):
    expression = pd.read_csv(expression_path, index_col=0, keep_default_na=False, dtype={0: str})
    if expression.index.has_duplicates:
        expression = expression.groupby(level=0).mean()
    expression = expression.loc[(expression > 0).mean(axis=1) >= 0.9]

    symbols = pd.read_csv(ppi_dir / "symbol2id.csv", index_col=0, dtype=str)["ensembl2"]
    gene_ids = pd.read_csv(ppi_dir / "map_gene_protein.csv", dtype=str)["gene_id"]
    database_rows = pd.Series(np.arange(len(gene_ids)), index=gene_ids)
    database_rows = database_rows[~database_rows.index.duplicated()]
    mapping = symbols.reindex(expression.index).map(database_rows).dropna()
    if mapping.empty:
        raise ValueError("No expressed genes map to the selected PPI database")

    graph = _read_ppi(ppi_dir / "ppi_database.npy", mapping.to_numpy(dtype=int))
    graph.setdiag(0)
    graph.eliminate_zeros()
    # The cutoff selects genes. Their full weighted subnetwork is used for scoring.
    selected = np.flatnonzero((graph >= ppi_level).getnnz(axis=1))
    return expression.loc[mapping.index].iloc[selected], graph[selected, :][:, selected]


def _stage_groups(source, samples):
    table = pd.read_csv(source / "group.csv", dtype={"stage": str}, keep_default_na=False)
    starts, ends = table["start"].to_numpy(), table["end"].to_numpy()
    if (not len(table) or starts.dtype.kind not in "iu" or ends.dtype.kind not in "iu"
            or starts[0] != 0 or ends[-1] != len(samples)
            or not np.array_equal(starts[1:], ends[:-1]) or np.any(ends - starts < 2)):
        raise ValueError("group.csv must give contiguous sample ranges with at least two samples per stage")
    stages = table["stage"].tolist()
    sample_sheet = source / "groups.csv"
    if sample_sheet.is_file():
        assignments = pd.read_csv(sample_sheet, dtype=str, keep_default_na=False)
        ids = pd.Index(assignments["sample"])
        if not (samples.equals(ids) or samples.equals(ids.str.replace("-", ".", regex=False))):
            raise ValueError("groups.csv sample IDs must follow the expression column order")
        stages = [assignments["stage"].iloc[start] for start in starts]
        if assignments["stage"].tolist() != np.repeat(stages, ends - starts).tolist():
            raise ValueError("groups.csv stages disagree with the group.csv ranges")
    if len(set(stages)) != len(stages):
        raise ValueError("Stage labels must be unique")
    return stages, starts, ends


def _load_processed_panel(root, dataset, source, species):
    processed = root / "data" / "process" / dataset
    mapped = root / "data" / "process_sparse" / dataset
    mapping_path = mapped / "gene_mapping.csv"
    use_mapping = mapping_path.is_file()
    if use_mapping:
        processed = mapped
        ppi = _ppi_directory(root, species) / "ppi_database.npy"
    else:
        ppi = processed / "ppi.npz"
        if not ppi.is_file():
            ppi = processed / "ppi.npy"

    filename = f"{dataset}.csv"
    expression = pd.read_csv(processed / filename, index_col=0, keep_default_na=False, dtype={0: str})
    source_samples = pd.read_csv(source / filename, index_col=0, nrows=0).columns
    if not expression.index.is_unique or not expression.columns.equals(source_samples):
        raise ValueError("Expression needs unique gene rows and the original source sample order")
    mapping = None
    if use_mapping:
        rows = pd.read_csv(mapping_path, dtype={"gene": str}, keep_default_na=False)
        if rows["gene"].tolist() != expression.index.tolist():
            raise ValueError("gene_mapping.csv must follow the processed expression row order")
        mapping = rows["global_ppi_row"].to_numpy(dtype=int)
    return expression, _read_ppi(ppi, mapping)


def load_cohort(root, dataset, retained=None, *, prepare=False, species=None, ppi_level=None):
    source = root / "data" / "source" / dataset
    if prepare:
        ppi_dir = _ppi_directory(root, species)
        if ppi_level is None:
            ppi_level = 0.8
        if not 0 < ppi_level <= 1:
            raise ValueError("PPI level must be in (0, 1]")
        expression, graph = _prepare_panel(source / f"{dataset}.csv", ppi_dir, ppi_level)
    else:
        expression, graph = _load_processed_panel(root, dataset, source, species)

    stages, starts, ends = _stage_groups(source, expression.columns)
    keep = list(range(len(stages))) if retained is None else [stages.index(stage) for stage in retained]
    if keep[0] != 0 or keep != sorted(set(keep)):
        raise ValueError("Retained stages must start with the healthy stage and follow source order")
    selected = np.concatenate([np.arange(starts[i], ends[i]) for i in keep])
    counts = (ends - starts)[keep]
    groups = np.split(np.arange(len(selected)), counts.cumsum()[:-1])
    edges = _graph_edges(graph, len(expression))
    return expression.iloc[:, selected], [stages[i] for i in keep], groups, edges
