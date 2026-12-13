"""Hybrid alignment options shared by the lightweight CLI and execution layers."""

LOCAL_METHODS = ("local-frame", "guarded", "independent")
ENRICHMENT_METHODS = ("macse", "adaptive", "adaptive-evidence", *LOCAL_METHODS)
