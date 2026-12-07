"""Section-only integration with versioned expanded explicit name map."""
from pathlib import Path
from analysis.v5 import part1_section_integration as core

core.MAP = Path("analysis/v5/taxonomy/section_regional_explicit_v2.csv")

if __name__ == "__main__":
    core.main()
