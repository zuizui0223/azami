"""Versioned section-only covariance analysis; original estimand unchanged."""
from pathlib import Path
from analysis.v5 import part1_section_integration as core
core.MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
if __name__=="__main__":core.main()
