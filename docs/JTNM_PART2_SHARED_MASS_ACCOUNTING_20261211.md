# Part II — exact shared/excess climate mass accounting (2026-12-11)

Retrospective arithmetic audit of the existing density-band result; no new source access, empirical fit or model changes. The pending five-axis density-band analysis is separate.

Original artifact 16486965998, SHA256 0abee432de5b27bd1a1c5094d6c8b530a6e7ef53ba54dbcce2db82a547debbbb, independently checked, both ZIP CRCs pass. Executed script analysis/v5/jtnm_shared_mass_audit.py commit 83b8d44ab31fe6a271a6fad63740572b5d7841d9, exact local/Git blob ec272e8d466ac88de7bd73b00f015b32540856ca, SHA256 f55c1fcddb958249af86d9b7f6f037fb7f6c3f349c2c00e50985e975ba376b24. All 288 band-state rows, 96 whole-range summaries; nonnegative excess joint masses and all joint, shared, excess and composition-conservation identities pass, maximum error 5.800916e-15. Two executions produce byte-identical three output files. Code/results ZIP SHA256 020fddc7cbec3a0f87ca322eed6d78e4044d361a43ff3cce92faff0a4b95abc0.

For each smoothed PC3 cell let pN,pI denote climate occupancy probability after the original availability adjustment, m=min(pN,pI), and hN,hI the conditional high-chroma probabilities. Exact identity: delta P = sum(m*(hI-hN)) + sum((pI-m)*hI-(pN-m)*hN). Calculate both terms from existing band aggregate masses and conditional frequencies. This decomposes net frequency differences, not causal effects. Excess probability can occur in cells occupied by both arms; it is not identical to novel climate, or the outer HDR band.

CV high-chroma, all common-availability introduced/native comparisons, percentage points:

| Background | Weight | Total | Shared | Excess | Shared fraction of net % | Inside95 shared fraction of net % |
|---|---|---:|---:|---:|---:|---:|
| buffer200km | record | 7.119450 | 5.632797 | 1.486654 | 79.1184 | 74.8126 |
| buffer200km | observer | 6.131430 | 4.936623 | 1.194807 | 80.5134 | 74.4599 |
| full_WCVP | record | 6.956876 | 5.470324 | 1.486552 | 78.6319 | 74.7202 |
| full_WCVP | observer | 5.897914 | 4.804574 | 1.093340 | 81.4623 | 75.9196 |

Primary shared terms (pp) core +2.1296, ring +3.1967, outside +0.3065. Excess terms core +1.1869, ring -3.1163, outside +3.4161. Thus the outer band has a large net joint mass increase, but much of the whole-range net high-chroma difference is accounted for by conditional differences on shared PC3 climate mass, particularly within native95. This differs from the symmetric three-band within-band contribution in the prior report and should not be added to it. Negative components and both species/controls/all three chroma states retained.

No exact continuous five-axis adjustment, uncertainty interval or causal inference. The shares are arithmetic fractions of a net contrast (not variance explained), and can be unstable when net contrasts are close to zero. Pending run48722042842 remains necessary to evaluate five-axis support. No Part I, main, manuscript or permission changes.

Reproduce: python analysis/v5/jtnm_shared_mass_audit.py --source ORIGINAL_DENSITY_ZIP --out OUTPUT_DIR.
