# GEB v50 — December 25 v49 prose restored with December 29 evidence

[Main PDF](Cirsium_GEB_v50_Main.pdf) · [Main Word](Cirsium_GEB_v50_Main.docx) · [Supporting PDF](Cirsium_GEB_v50_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v50_Supporting.docx)

[Fig. 1](Fig1.pdf) · [Fig. 2](Fig2.pdf) · [Fig. 3 (R1)](Fig3.pdf) · [Fig. 4 (R2)](Fig4.pdf) · [Fig. 5 (R3)](Fig5.pdf)

## Revision scope

- The textual baseline is the exact 25 December v49 main document at [PR #352](https://github.com/zuizui0223/azami/pull/352), commit `f6ad2d535e1268fc4f0362d6f0057cc7a837dfd5`. Its Introduction, Conclusion, title, references and most of its Discussion are restored verbatim. Aim and R1–R3 narrative are retained. 94 of 122 pre-figure paragraphs are untouched.
- The adopted evidence is the verified 29 December [v43](../GEB_v43/README.md) package and [v42 aggregate analysis](../GEB_v42/aggregate/). The 28 edited prose paragraphs reconcile measurement methods, sample counts, estimates, statistical qualifications and historical sensitivities with that evidence. No ecological refit or method change. Full-family Holm support remains limited to the chroma association; all three focal pointwise intervals exclude zero.
- All five main figures, their captions, and both supporting-document files are exact v43 copies. Historical v49 figures, old outline rotation results and unreproduced exterior-volume percentages were not restored as current evidence. The current matched-depth benchmarks are reported using the values already present in Appendix S2.
- This is a working manuscript, not submitted or published.

## Reproduce
Run `restore_v49_prose.py --historical <exact v49 Main.docx> --current ../GEB_v43 --out <output>` from the repository. The historical DOCX SHA256 and unchanged figure images/captions are checked by the script. The Actions workflow renders and checks the resulting package and exact SI/figure file equality.
