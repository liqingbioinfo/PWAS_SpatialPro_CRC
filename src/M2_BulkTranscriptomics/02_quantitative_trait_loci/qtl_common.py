"""
qtl_common.py -- helpers shared by the stage scripts of the M2 QTL tutorial.

Config conventions (see config/qtl.example.yaml):
  * cohort YAMLs select PQTL by default or PWAS_PREP for stages 1-3.
  * every derived file lives under OUTPUT.dir/<stage folder>/<COHORT>.<name>, built by paths(),
    so stage N always finds stage N-1's output without the config repeating it;
  * optional PATH_REMAP {prefix: replacement} lets one config serve a cluster and a laptop.
"""
import os
import sys

import numpy as np
import pandas as pd
import yaml


def die(msg):
    sys.exit("ERROR: " + msg)


def load_config(path, section="PQTL"):
    with open(path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        die("invalid YAML (expected a top-level mapping): " + path)
    # Flat standalone configs (including the tutorial) still work.
    if "PQTL" in cfg or "PWAS_PREP" in cfg or section != "PQTL":
        selected = cfg.get(section)
        if not isinstance(selected, dict):
            die(f"config has no {section} section: {path}")
        shared = {k: cfg[k] for k in ("CHROMS", "PATH_REMAP") if k in cfg}
        cfg = {**shared, **selected}
    # Accept older flat tutorials and pre-migration cohort files.
    if "QTL" in cfg:
        if "MAPPING" in cfg:
            die("Specify only one of MAPPING and legacy QTL")
        cfg["MAPPING"] = cfg.pop("QTL")
    for key in ("COHORT", "OUTPUT"):
        if key not in cfg:
            die(f"config has no {key}: {path}")
    return cfg


def resolve_path(path, cfg):
    """Rewrite a path through PATH_REMAP (longest matching prefix wins, if its target exists)."""
    remap = cfg.get("PATH_REMAP") or {}
    if path is None or not remap:
        return path
    path = str(path)
    for key in sorted((k for k in remap if path.startswith(k)), key=len, reverse=True):
        new = (remap[key] + path[len(key):]).replace("\\", "/").replace("//", "/")
        if os.path.exists(remap[key]) or os.path.isdir(os.path.dirname(new)):
            return new
    return path


def get(cfg, dotted, default=None, required=False):
    """get(cfg, "PHENOTYPE.input_file") with an optional default; paths are not resolved here."""
    node = cfg
    for part in dotted.split("."):
        if isinstance(node, dict) and part in node and node[part] is not None:
            node = node[part]
        else:
            if required:
                die(f"config is missing {dotted}")
            return default
    return node


def input_path(cfg, dotted, required=True):
    p = resolve_path(get(cfg, dotted, required=required), cfg)
    if p is not None and required and not os.path.exists(p):
        die(f"{dotted} not found: {p}")
    return p


def paths(cfg):
    """All derived files, one place. Stage folders are created on demand by the writer."""
    root = resolve_path(get(cfg, "OUTPUT.dir", required=True), cfg)
    c = str(cfg["COHORT"])
    j = os.path.join
    return {
        "full":            j(root, "1_phenotype", f"{c}.phenotype.full.csv"),
        "complete":        j(root, "1_phenotype", f"{c}.phenotype.complete.csv"),
        "covariates":      j(root, "1_phenotype", f"{c}.covariates.csv"),
        "factor_dir":      j(root, "2_hidden_factors"),
        "design":          j(root, "2_hidden_factors", f"{c}.covariates_and_factors.txt"),
        "residuals":       j(root, "3_residuals", f"{c}.residuals.csv"),
        "residuals_int":   j(root, "3_residuals", f"{c}.residuals.int.csv"),
        "filtered":        j(root, "4_filter_impute", f"{c}.residuals.filtered.csv"),
        "filter_report":   j(root, "4_filter_impute", f"{c}.missingness_report.tsv"),
        "bed":             j(root, "5_bed", f"{c}.{get(cfg, 'OUTPUT.bed_label', 'phenotype')}.bed.gz"),
        "bed_map":         j(root, "5_bed", f"{c}.feature_positions.tsv"),
        "qtl_dir":         j(root, "6_qtl"),
    }


def require_fresh(path, upstream, rerun):
    """Stop if `path` is missing or older than any existing upstream file it was built from, so a
    rerun of an earlier stage can never be silently combined with stale later outputs."""
    if not os.path.exists(path):
        die(f"missing {path}; run {rerun} first")
    t = os.path.getmtime(path)
    newer = [u for u in upstream if os.path.exists(u) and os.path.getmtime(u) > t]
    if newer:
        die(f"{path} is older than {newer[0]}; an earlier stage was rerun. Rerun {rerun} first.")


def ensure_dir(path):
    d = os.path.dirname(path) if os.path.splitext(path)[1] else path
    if d:
        os.makedirs(d, exist_ok=True)


def sep_for(path, override=None):
    """Field separator: PHENOTYPE.delimiter (tab | comma) if given, else tab for .tsv/.txt/.bed (optionally .gz), else comma."""
    if override:
        return {"tab": "\t", "comma": ","}.get(str(override).lower()) or die("delimiter must be tab or comma")
    return "\t" if path.endswith((".tsv", ".txt", ".bed", ".tsv.gz", ".txt.gz", ".bed.gz")) else ","


def read_table(path, index_col=0):
    return pd.read_csv(path, sep=sep_for(path), index_col=index_col)


def int_rows_nan_safe(df):
    """Rank-based inverse normal transform per row (feature), over observed values only; NA stays NA."""
    from scipy.stats import norm
    vals = df.to_numpy(dtype=float, copy=True)
    for i in range(vals.shape[0]):
        row = vals[i]
        ok = ~np.isnan(row)
        n = int(ok.sum())
        if n:
            ranks = pd.Series(row[ok]).rank(method="average").to_numpy()
            row[ok] = norm.ppf(ranks / (n + 1))
    return pd.DataFrame(vals, index=df.index, columns=df.columns)


def n_hidden_factors(n_samples):
    """Sample-size rule for the number of PEER factors: 15 / 30 / 45 / 60 for < 150 / < 250 / < 350 / >= 350."""
    if n_samples < 150:
        return 15
    if n_samples < 250:
        return 30
    if n_samples < 350:
        return 45
    return 60


def banner(script, cfg_path, cfg):
    print(f"{script}")
    print(f"  config : {os.path.abspath(cfg_path)}")
    print(f"  cohort : {cfg['COHORT']}  modality: {get(cfg, 'PHENOTYPE.modality', 'unspecified')}")
