"""
figure_colors.py

Shared order, colours and display names for Figure 1, imported by
plot_sankey.py (panel A) and plot_biome_maps.py (panel B), so both panels
always use the same colour for the same panel and habitat category.
Edit colours here if needed.
"""

# Panels (Sankey left column, one map each), top to bottom
PANELS = ["Host-associated", "Aquatic", "Engineered", "Terrestrial"]

PANEL_COLORS = {
    "Host-associated": "#E05A4E",
    "Aquatic":         "#4A8FC9",
    "Engineered":      "#F4A259",
    "Terrestrial":     "#5BB75F",
}

# Habitat category -> colour (Sankey right column, map dots)
CATEGORY_COLORS = {
    # Host-associated
    "Human digestive system":       "#B2182B",
    "Mammal digestive system":      "#E05A4E",
    "Bird digestive system":        "#F4A6A0",
    "Fish digestive system":        "#FDB863",
    "Insect digestive system":      "#8C510A",
    "Animal digestive system":      "#762A83",
    "Human other body sites":       "#DE77AE",
    "Plants":                       "#7FBC41",
    "Other host-associated":        "#BABABA",
    # Aquatic
    "Marine":                       "#2166AC",
    "Freshwater":                   "#67A9CF",
    "Thermal springs":              "#F46D43",
    "Non-marine saline & alkaline": "#8073AC",
    "Aquaculture":                  "#35978F",
    # Engineered and terrestrial
    "Engineered ecosystems":        "#F4A259",
    "Soil":                         "#5BB75F",
}

OTHER = "#707070"        # "Other" on the maps when --top was used

# Long names wrapped in narrow legends
WRAP = {"Non-marine saline & alkaline": "Non-marine saline\n& alkaline"}
