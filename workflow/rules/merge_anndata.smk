# workflow/rules/merge_anndata.smk
# Rules for merging per-capture AnnData objects
#
# When subsets are configured, the merge step also applies cell-level
# filtering via the subset's samples.csv.  Per-capture objects are shared
# across subsets and built only once.
#
# The merge always reads the raw per-capture objects written by create_anndata
# (per_capture_raw/). When Scrublet runs, its obs columns (doublet_score,
# predicted_doublet, predicted_scrublet, predicted_cross_lineage_doublet, ...)
# are restored from the persisted doublets/<capture>.csv (#49), so the
# annotation stage (rule annotate) and the assembly stage can run separately.
#
# "Do even less" raw-deposit path: when params.skip_scrublet (or params.raw_only)
# is set, or scrublet is not among params.doublets.engines, no doublet CSVs are
# read and no scrublet columns are added: the merged object is a raw aggregate.

def _merge_doublet_calls(capture_list):
    if not merge_doublet_csvs_needed():
        return []
    return [str(out_dir / ("doublets/" + str(c) + ".csv")) for c in capture_list]

def _merge_lineages(capture_list):
    """Lineage CSVs attached as obs columns (#50)."""
    if not merge_lineage_csvs_needed():
        return []
    return [str(out_dir / ("lineages/" + str(c) + ".csv")) for c in capture_list]

def _merge_somatifind():
    """somatifind results root, declared as an input for change detection (#50)."""
    return [somatifind_root()] if somatifind_root() else []

_attach_params = dict(
    restore_scrublet = scrublet_in_merge(),
    attach_doublets = doublets_enabled() and attach_cfg()['doublets'],
    somatifind_root = somatifind_root(),
)

if use_subsets:
    rule merge_anndata_captures:
        """
        Merge per-capture AnnData objects for a named subset.
        Filters cells to the subset's samples.csv before merging.
        """
        input:
            h5ad_files = lambda wc: expand(
                out_dir / "per_capture_raw/{capture}.h5ad",
                capture=subset_captures[wc.subset]
            ),
            doublet_calls = lambda wc: _merge_doublet_calls(subset_captures[wc.subset]),
            lineages = lambda wc: _merge_lineages(subset_captures[wc.subset]),
            somatifind = _merge_somatifind(),
            # captures_file is also declared as an input so an edit to pool_id /
            # preparation re-triggers the merge; the script reads it from params.
            captures_file = config['deps'].get('captures', [])
        output:
            merged = out_dir / "{subset}/merged.h5ad"
        log:
            log_dir / "{subset}/merge_anndata.log"
        params:
            samples_file = lambda wc: subset_samples[wc.subset],
            captures_file = config['deps'].get('captures', ''),
            min_counts = config.get('params', {}).get('min_counts'),
            max_counts = config.get('params', {}).get('max_counts'),
            min_features = config.get('params', {}).get('min_features'),
            max_features = config.get('params', {}).get('max_features'),
            max_pct_mt = config.get('params', {}).get('max_pct_mt'),
            max_pct_ribo = config.get('params', {}).get('max_pct_ribo'),
            filter_doublets = config.get('params', {}).get('filter_doublets', True),
            expected_n_vars = config.get('params', {}).get('expected_n_vars'),
            **_attach_params
        # conda:
            # "../envs/scanpy.yaml"
        container:
            "docker://ghcr.io/swarbricklab/mkobj-scanpy@sha256:f53e2dd5b4a75a4230a95fcd9f3373ba312faffbd35f65d984d9c69e9c4e795d"
        script:
            "../scripts/merge_anndata.py"
else:
    rule merge_anndata_captures:
        """
        Merge all per-capture AnnData objects into a single merged object.
        Uses anndata.concat for proper concatenation.
        """
        input:
            h5ad_files = expand(out_dir / "per_capture_raw/{capture}.h5ad", capture=captures),
            doublet_calls = _merge_doublet_calls(captures),
            lineages = _merge_lineages(captures),
            somatifind = _merge_somatifind(),
            # captures_file is also declared as an input so an edit to pool_id /
            # preparation re-triggers the merge; the script reads it from params.
            captures_file = config['deps'].get('captures', [])
        output:
            merged = out_dir / "merged.h5ad"
        log:
            log_dir / "merge_anndata.log"
        params:
            samples_file = config['deps'].get('samples', ''),
            captures_file = config['deps'].get('captures', ''),
            min_counts = config.get('params', {}).get('min_counts'),
            max_counts = config.get('params', {}).get('max_counts'),
            min_features = config.get('params', {}).get('min_features'),
            max_features = config.get('params', {}).get('max_features'),
            max_pct_mt = config.get('params', {}).get('max_pct_mt'),
            max_pct_ribo = config.get('params', {}).get('max_pct_ribo'),
            filter_doublets = config.get('params', {}).get('filter_doublets', True),
            expected_n_vars = config.get('params', {}).get('expected_n_vars'),
            **_attach_params
        # conda:
            # "../envs/scanpy.yaml"
        container:
            "docker://ghcr.io/swarbricklab/mkobj-scanpy@sha256:f53e2dd5b4a75a4230a95fcd9f3373ba312faffbd35f65d984d9c69e9c4e795d"
        script:
            "../scripts/merge_anndata.py"
