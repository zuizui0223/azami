# Figure 3 | Native-range observations and shared phenotypes

[Proof with clickable observation links](F3_linked_proof.pdf) · [Figure PDF](Fig3.pdf) · [450 dpi PNG](Fig3.png) · [Photo and measurement record](F3_linked.json) · [GEB design references](GEB_figure_notes.md)

The analytical cohort was recovered in [the ID match](https://github.com/zuizui0223/azami/actions/runs/52516619951). Each photo belongs to the matching public iNaturalist observation. The numerical unit is the observation. Individual heads were not remeasured. A multi-photo record cannot establish which particular head contributed each median. No coordinates are included.

The previous [R1 replay](https://github.com/zuizui0223/azami/actions/runs/52514249509) selected two comparisons near their respective affinity-bin means, sharing a focal taxon. We also show the third pair among these taxa. The three examples do not constitute an independent test. The public photograph screen used CC BY, CC BY-SA and CC0 candidates, prioritized observations near the peak of the three-way shared density, and considered framing, visibility and licensing. The final photographs are CC BY or CC0. Cropping is for display only.

The three-way minimum is a descriptive visualization. The model uses each pair’s two-way minimum over the full 3D grid. We matched all three recomputed overlap values uniquely to the plotted pair array at absolute tolerance 1e-12 and checked the original two affinities. The peak of the three-way minimum is a grid location, not an optimum or an ancestral state.

## Reproduction

From this directory, download each original URL in F3_linked.json to orig/PHOTO_ID.jpg (use the numeric ID). Use Python with NumPy, Pillow, Matplotlib and PyMuPDF. Run `python linked_figure.py . . orig rendered`. The script verifies the original files' SHA-256 digests, observed trait coordinates, shared masses and pair assignments. The included arrays contain anonymous pair coordinates, bin summaries and the three taxon grids. No private archive is required to draw the figure.
