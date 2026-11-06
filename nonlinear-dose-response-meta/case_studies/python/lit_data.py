"""Extracted ORR-by-PD-L1 data for the ORR case study (Section 5.2).
Single source of truth: case_studies/data/binary_feed_literature.csv (also used by the R script).
Columns: study, start/end (PD-L1 %, interval [start, end)), responders, n, drug, line, design, derivation, role.
role: core = five monotherapy RCTs from Xu et al.; new = EMPOWER-Lung 1 and KEYNOTE-001 (1L);
      new_rw = real-world cohorts (main analysis); sens_ricciuti / sens_china = sensitivity analyses only."""
from pathlib import Path
import pandas as pd
DATA = Path(__file__).resolve().parent.parent / 'data' / 'binary_feed_literature.csv'
D = pd.read_csv(DATA)
