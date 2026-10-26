"""Shared configuration of the SynerGPCR pipeline.

One place for the GPCRact operating point, the binder gate, the Monte Carlo settings and the
input-file lookup, so that no script carries its own copy of a threshold.

Operating point (released tables): L2 confidence_raw >= 0.40 and L3 confidence_raw >= 0.97.
Binder gate: a GPCRact cell counts only if binding_prob >= 0.5 (confidence_raw =
binding_prob * max(ago_prob, ant_prob), so the gate removes cells whose binder probability is
below 0.5 even when the product clears the threshold).

Data root: ``export SYNERGPCR_BASE=/path/to/data`` (default ``./data``).  A file is looked up
first directly under the root (the layout of the Zenodo archive) and then under the folder
layout of the original working tree (second entry of each pair in ``INPUTS``).
Outputs of the modules that write files go to ``SYNERGPCR_OUT`` (default ``./output``).

Python 3.9 compatible.
"""
import os
from pathlib import Path

BASE = Path(os.environ.get("SYNERGPCR_BASE", "./data"))
OUT_DIR = Path(os.environ.get("SYNERGPCR_OUT", "./output"))

# --- GPCRact operating point and binder gate (single source of truth) -------------------------
L2_T = 0.40
L3_T = 0.97
BINDER_GATE_MIN_PROB = 0.5

# --- Monte Carlo random-assignment null --------------------------------------------------------
N_REPS = 10_000
SEED = 0

LAYERS = ("L1", "L2", "L3", "L4")

# name -> (path directly under BASE [Zenodo layout], path under BASE [original working tree])
INPUTS = {
    "compound_chain_summary.csv": ("compound_chain_summary.csv",
                                   "Output/NAR_DBI/WebExport_v2/compound_chain_summary.csv"),
    "Compound_Chain_Catalog_v3.csv": ("Compound_Chain_Catalog_v3.csv",
                                      "Output/DB/GPCRactDB/Analysis/Compound_Chain_Catalog_v3.csv"),
    "Chain_Pattern_Distribution.csv": ("Chain_Pattern_Distribution.csv",
                                       "Output/DB/GPCRactDB/Analysis/Chain_Pattern_Distribution.csv"),
    "L3L4_Pair_Catalog_v1.csv": ("L3L4_Pair_Catalog_v1.csv",
                                 "Output/NAR_L3L4/Tables/L3L4_Pair_Catalog_v1.csv"),
    "Bioassay_MoA_Master_Integrated.csv": ("Bioassay_MoA_Master_Integrated.csv",
                                           "Output/DB/GPCRactDB/Bioassay_MoA_Master_Integrated.csv"),
    "Human_MoA_Master_Integrated.csv": ("Human_MoA_Master_Integrated.csv",
                                        "Output/DB/GPCRactDB/Human_MoA_Master_Integrated.csv"),
    "synergpcr_annotation_L2.csv": ("synergpcr_annotation_L2.csv",
                                    "GPCRactDB/results/denovo/synergpcr_annotation_L2.csv"),
    "synergpcr_annotation_L3.csv": ("synergpcr_annotation_L3.csv",
                                    "GPCRactDB/results/denovo/synergpcr_annotation_L3.csv"),
    "repurposing_view_full.csv": ("repurposing_view_full.csv",
                                  "Output/NAR_DBI/WebExport_v2/final_export/repurposing_view_full.csv"),
}


def input_path(name):
    """Resolve an input file name to a path under BASE.

    Names containing a slash are taken relative to BASE.  Registered names are tried in the
    Zenodo layout first, then in the original-tree layout; an unregistered plain name is looked
    up directly under BASE.  If nothing exists the Zenodo-layout path is returned (callers test
    ``.exists()``).
    """
    if "/" in name:
        return BASE / name
    flat, tree = INPUTS.get(name, (name, name))
    for rel in (flat, tree):
        if (BASE / rel).exists():
            return BASE / rel
    return BASE / flat


def passes_binder_gate(binding_prob):
    """Boolean mask / value: binding_prob >= BINDER_GATE_MIN_PROB."""
    return binding_prob >= BINDER_GATE_MIN_PROB
