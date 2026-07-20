"""Minimal package initializer for the GRN annotation service.

The upstream Protos initializers eagerly import optional structure,
visualization, graph, and model modules. This service imports the concrete GRN
and sequence modules it needs directly, so package initialization intentionally
has no side effects.
"""
