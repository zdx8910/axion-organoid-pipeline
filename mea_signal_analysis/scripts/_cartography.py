#!/usr/bin/env python3
"""Shared cartography role metadata and helpers."""

from __future__ import annotations

from typing import Dict, List


ROLE_LABELS: Dict[str, str] = {
    "R1_ultra_peripheral": "Ultra-peripheral node",
    "R2_peripheral": "Peripheral node",
    "R3_nonhub_connector": "Non-hub connector",
    "R4_nonhub_kinless": "Non-hub kinless node",
    "R5_provincial_hub": "Provincial hub",
    "R6_connector_hub": "Connector hub",
    "R7_kinless_hub": "Kinless hub",
}

ROLE_COLORS: Dict[str, str] = {
    "R1_ultra_peripheral": "#8c8c8c",
    "R2_peripheral": "#b58900",
    "R3_nonhub_connector": "#268bd2",
    "R4_nonhub_kinless": "#6c71c4",
    "R5_provincial_hub": "#859900",
    "R6_connector_hub": "#dc322f",
    "R7_kinless_hub": "#d33682",
    "unassigned": "#c7c7c7",
}

ROLE_ORDER: List[str] = [
    "R1_ultra_peripheral",
    "R2_peripheral",
    "R3_nonhub_connector",
    "R4_nonhub_kinless",
    "R5_provincial_hub",
    "R6_connector_hub",
    "R7_kinless_hub",
]

ROLE_THRESHOLDS = {
    "hub_zscore": 2.5,
    "ultra_peripheral_p": 0.05,
    "peripheral_p": 0.62,
    "nonhub_connector_p": 0.80,
    "provincial_hub_p": 0.30,
    "connector_hub_p": 0.75,
}


def role_display_name(role: str) -> str:
    return ROLE_LABELS.get(role, str(role))


def role_sort_key(role: str) -> int:
    try:
        return ROLE_ORDER.index(role)
    except ValueError:
        return len(ROLE_ORDER)
