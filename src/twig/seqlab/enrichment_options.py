"""Hybrid alignment options shared by the lightweight CLI and execution layers."""

INDEPENDENT_METHODS = ("independent", "independent-local")
LOCAL_METHODS = ("local-frame", "guarded", *INDEPENDENT_METHODS)
ENRICHMENT_METHODS = ("macse", "adaptive", "adaptive-evidence", *LOCAL_METHODS)
