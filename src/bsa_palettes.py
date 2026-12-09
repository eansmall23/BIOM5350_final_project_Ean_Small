"""Single source of colours for all BSA figures (plots, PyMOL, ChimeraX).

Pick a scheme with the environment variable BSA_PALETTE (default below).
original/okabe_ito/jewel/coastal pass colour-blind checks; ember/nightfall/sorbet
were chosen for looks (user preference, 2026-12-07). ember is the default.
"""
import os

PALETTES = {
    # original scheme
    "original": {"CDR1": "#1baf7a", "CDR2": "#eb6834", "CDR3": "#2a78d6",
                 "Framework": "#eda100"},
    # Okabe-Ito: the standard colour-blind-safe set used across journals
    "okabe_ito": {"CDR1": "#009E73", "CDR2": "#E69F00", "CDR3": "#0072B2",
                  "Framework": "#CC79A7"},
    # Jewel: CDR3 as the warm 'hero', CDR1/2 cool, framework gold
    "jewel": {"CDR1": "#14a39a", "CDR2": "#7a5cc7", "CDR3": "#d6465f",
              "Framework": "#e8a33d"},
    # Coastal: same hue roles as the original, deeper and less neon
    "coastal": {"CDR1": "#1f9e89", "CDR2": "#e07a3f", "CDR3": "#3b5bdb",
                "Framework": "#c2417a"},
    # Ember: CDRs as one warm family (light -> deep, CDR3 strongest),
    # framework the cool complement
    "ember": {"CDR1": "#f2a65a", "CDR2": "#e0605e", "CDR3": "#a4243b",
              "Framework": "#3d7f8c"},
    # Nightfall: CDRs as a blue family (sky -> navy), framework gold
    "nightfall": {"CDR1": "#6db3dc", "CDR2": "#3f72b8", "CDR3": "#1f3a7a",
                  "Framework": "#e3a539"},
    # Sorbet: soft modern pastels with enough depth to read on grey
    "sorbet": {"CDR1": "#5fbf9f", "CDR2": "#f2b84b", "CDR3": "#e0697f",
               "Framework": "#6a7fc1"},
    # --- blue-CDR3 variants -------------------------------------------------
    # Ember blue: warm CDR1/2 from Ember, cobalt CDR3, sage framework
    "ember_blue": {"CDR1": "#f2a65a", "CDR2": "#e0605e", "CDR3": "#2f62b8",
                   "Framework": "#6f9a5e"},
    # Harbor: gold + terracotta CDR1/2, cobalt CDR3, plum framework
    "harbor": {"CDR1": "#e8b04a", "CDR2": "#d9705a", "CDR3": "#2f62b8",
               "Framework": "#8a5a9e"},
    # Tide: CDRs a brighter blue family (sky -> royal), framework gold
    "tide": {"CDR1": "#7cc0e6", "CDR2": "#4a86d0", "CDR3": "#2246a8",
             "Framework": "#e3a539"},
    # --- ColorBrewer Spectral (9-class) subsets -------------------------------
    # Spectral split: CDRs on the cool arm (light -> deep), framework warm arm
    "spectral_split": {"CDR1": "#abdda4", "CDR2": "#66c2a5", "CDR3": "#3288bd",
                       "Framework": "#f46d43"},
    # Spectral mixed: alternating arms, framework the red end
    "spectral_mixed": {"CDR1": "#66c2a5", "CDR2": "#fdae61", "CDR3": "#3288bd",
                       "Framework": "#d53e4f"},
}
DEFAULT = "spectral_mixed"

# neutrals for the structures (antigen surface darker than pale framework,
# outlines darker still so the two greys stay separable)
NEUTRALS = {"antigen": "#a9a8a3", "fw_rest": "#d6d3cb", "outline": "#5f5e5a"}


def palette(name=None):
    name = name or os.environ.get("BSA_PALETTE", DEFAULT)
    return name, PALETTES[name]
