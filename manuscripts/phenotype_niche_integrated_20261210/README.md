# Integrated R1–R4 manuscript package — 10 December 2026

**Author-review candidate, not a submission-ready revision.** No new fitting, protected raw data, changes to original Word manuscript or main. This editorial branch starts from PR217's adopted Part I synthesis; Part II evidence is pinned to PR218 head 77d99f43814a06bb66bbc1607868893005ddfef7. The analysis branches remain separate; this PR does not merge them.

## Deliverables
- [Compact integrated English text](MANUSCRIPT_EN.md): journal-neutral author-review draft; Abstract and Results unchanged from the expanded draft. Analytical settings are preserved in the supplement. [Expanded draft (7,151 words)](https://github.com/zuizui0223/azami/blob/368eac3eb7396592a0769e4e4b91f7251b63bde2/manuscripts/phenotype_niche_integrated_20261210/MANUSCRIPT_EN.md).
- [Figure captions and source ledger](FIGURES_AND_EVIDENCE.md).
- [Working Supporting Information](SUPPORTING_INFORMATION.md): S1 source/measurement/ascertainment, S2 adopted R1/R2, S3 full-range and regional occupancy, S4 conditional variance/common-distribution standardization/heldout SDM, S5 alternative spatial and temporal estimands and null results, S6 restricted data and code availability, S7 detailed model specifications and eligibility. Original head-level provenance and journal-formatted SI remain unresolved.
- [Global spatiotemporal reconciliation](GLOBAL_SPATIOTEMPORAL_EVIDENCE_20261210.md): retain full 161,089-record scope; regional background and historical gates do not restrict the primary global results.
- [Figure generator](build_figures.py), tested with actual downloaded aggregate ZIPs. It checks exact source SHA256 and ZIP CRCs, exports editable SVG, PNG and selected aggregate CSVs, no fitting. Run:
  `python build_figures.py --archive-dir /path/to/verified/archives --output-dir figures`.
  The rendered figure files and extracted data are supplied as a separate downloadable aggregate package in the accompanying conversation; they are not committed in this editorial PR. Archive URLs may expire; retain local aggregate files. Figures 1–3 use the original/adopted materials pending final layout harmonization.

## 主張の採用方針（日本語）
タイトル案: Shared floral phenotypic repertoires across climatic displacement in thistles

主題は「環境の多様化・変位に対して、どの階層でどれだけ花形質分布が異なるか」。種内変異の大きさ自体を侵入成功の原因として検定した研究ではない。
- R1: 種内変異70.5%と、気候親和性と種間TPD重複の弱い正の対応。種内局所対応は不確実。両階層の係数差を検定した結果ではない。
- R2: 降水と画像基準の向き、降水季節性と彩度の探索的部分関連。過去Holm30の不支持を保持し、普遍的な選択機構にはしない。
- R3: 同一生観察で環境と花形質の分布を比較。年間気候コア外の選択を外した全観察、等観察者数感度、在来域内の地域除外対照を中心に据える。原R hypervolume、地域ecospat、方向性HDR共有・確率密度重複は混同しない。
- R4: 気候分散の条件付き分解、共通の連続形質確率分布への標準化、背景環境への標準化、独立地域・観察者保留の形質混合SDM。気候変位の説明に測定された頭花形質構成だけでは不十分という結論。小さい正の予測効果と背景依存性も保持する。

アザミを選ぶ理由: 同じ頭花構造を用いて地理的に多様化した多数分類群と高密度な同一種の移入事例を比較できる。二種の選定は既存の全源データ支持条件で確認済み。繁殖様式の差は比較の生物学的背景であり、二種から繁殖戦略の効果を因果的に推定できない。

## Stop rule
All planned A–D2 runs completed. No further outcome-search analyses are proposed. Earlier R4 low-chroma frequency, local/geographic/rarity/bee/SDM nulls and support failures are retained as supporting explorations, not deleted or promoted to independently confirmed mechanisms. Independent sex/stage/measurement calibration remains unresolved. No claims of evolutionary convergence, genetic adaptation, physiological niche expansion, causal attribution or confirmed new general-purpose SDM algorithm. Common source/photographic Methods are now aligned with archived implementations and the working SI. The archived one-row-per-observation input is distinct from the old observation×photo aggregation script. Exact all-axis head-contributor replay, detector training/provenance, original source acquisition dates, RSDS full metadata, reference-list formatting, rights/attribution and privately maintained manuscript/SI remain unresolved. Main text condensed to 4,577 whitespace-delimited words including headings, links, equations and production notes (previously 7,151); working SI 5,348 words. Abstract and Results preserved exactly. Journal-specific formatting, bibliography and original private manuscript reconciliation remain open.
