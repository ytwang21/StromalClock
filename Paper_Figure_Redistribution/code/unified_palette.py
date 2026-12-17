"""Shared semantic palettes: lineage reference, Fig1 B/C subtype, Extend Fig1 celltype."""
from pathlib import Path
import json
HOME=Path(__file__).resolve().parents[1]
PROJECT=HOME.parent
LINEAGE={'Fibroblast':'#B84C55','Endothelial':'#337CB5'}
GENERAL=json.loads((HOME/'Main_Fig/Fig1/config_used.json').read_text())['general_colors']
EXT=PROJECT/'F1_StromalAtlas/extended_figure1_subtype'
FINE_BY_LINEAGE=json.loads((EXT/'color_map.json').read_text())['celltype_colors']
FINE={ct:color for group in FINE_BY_LINEAGE.values() for ct,color in group.items()}
def query_color(key):
    lin,name=key.split('__',1)
    if lin=='Cross_lineage':return '#7C739A'
    if name in ['all','Global']:return LINEAGE[lin]
    if name in GENERAL:return GENERAL[name]
    return FINE[name]
def celltype_color(celltype):return FINE[celltype]
