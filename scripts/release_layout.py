"""Canonical public figure-module paths; source-project paths are separate provenance."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MODULES={1:'F1_StromalAtlas',2:'F2_ModelPerformance',3:'F3_Model features',4:'F4_GWAS analysis',5:'F5_Drug response'}
def figure_dir(number):return ROOT/MODULES[number]/'figures'
