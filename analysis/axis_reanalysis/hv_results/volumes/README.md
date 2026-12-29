# Figure 5 | Area-proportional hypervolumes

[PDF](Fig5.pdf) · [PNG](Fig5.png) · [Estimates](../volume_summary.csv)

![Climate and flower-head hypervolumes](Fig5.png)

**Figure 5. Most of the climatic space occupied in introduced ranges fell outside native climatic space, whereas flower-head traits largely remained within native trait space.** Circle areas represent the relative volumes of 95% highest-density regions for five annual climate variables (a, c) and three flower-head traits (b, d). The introduced circle (orange plus purple) has the same area in all panels. Purple represents the intersection with the native circle (teal plus purple). Bold percentages give the share of introduced volume within native space. KDE overlap measures shared probability mass. Circle positions and shapes are schematic. Areas are comparable within panels only. Native and introduced samples comprised 45,800 and 40,479 observations of *Cirsium arvense* and 30,494 and 43,989 of *C. vulgare*, respectively.

Run `python build.py` using numpy, pandas, scipy and matplotlib. Native and shared volumes are divided by introduced volume before averaging over climate integration batches. The script solves the two-circle intersection equation and checks each rendered area ratio using numerical quadrature. The 100% value describes the fitted 95% region on a lattice. Individual observations may fall outside that region.
