"""Single source of categorical colors for TabulaStromal figures."""
from pathlib import Path
import json
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap, to_hex, to_rgb

ROOT = next(p for p in Path(__file__).resolve().parents if (p/'Fig_distribution.md').exists())
HOME = ROOT / 'Paper_Figure_Redistribution'
GENERAL_ORDER = {'fibro': ['Myfibro', 'eFibro', 'iFibro', 'qFibro'],
                 'endo': ['ArtEC', 'CapEC', 'VenEC', 'EndoMT', 'MCs', 'LEC']}
REFERENCE = ['#9BCFC1', '#A4C4D1', '#B9A0CF', '#E4A9CD', '#F1C5D4', '#C2D6B4']
DEFAULT_GENERAL = dict(zip(['qFibro','eFibro','iFibro','Myfibro','ArtEC','CapEC','VenEC','EndoMT','MCs','LEC'],
    ['#9BCFC1','#A4C4D1','#B9A0CF','#E4A9CD','#9DB9C8','#B1CBB9','#C0B0D1','#DBB6A4','#C5BFA1','#D5B7C9']))
INK = '#293B46'
LINEAGE = {'Fibroblast': '#659D90', 'Endothelial': '#8F80AC'}
AGE_LABELS = ['<20', '20–29', '30–39', '40–49', '50–59', '60–69', '70–79', '80–89', '≥90']
AGE_EDGES = [0,20,30,40,50,60,70,80,90,121]
MODELS = ['ElasticNet', 'ExtraTrees', 'GradientBoosting', 'Lasso', 'MLP', 'RandomForest',
          'Ridge', 'SVR', 'Supervised_PCA_Ridge', 'XGBoost', 'IdealAge(DeepSets)',
          'IdealAge(Pseudobulk)', 'IdealAge(Ensemble)', 'JungClock']
ALIASES = {'DeepSets':'IdealAge(DeepSets)', 'Pseudobulk':'IdealAge(Pseudobulk)',
           'Ensemble':'IdealAge(Ensemble)', 'IDEAL-Age(DeepSets)':'IdealAge(DeepSets)',
           'IDEAL-Age(Pseudobulk)':'IdealAge(Pseudobulk)', 'IDEAL-Age(Ensemble)':'IdealAge(Ensemble)'}

def load_palette(level='general'):
    p = HOME / ('color_map_celltype_general.json' if level == 'general' else 'color_map_celltype.json')
    return json.loads(p.read_text()) if p.exists() else DEFAULT_GENERAL.copy()

def tint(color, amount=.7):
    return to_hex([v*(1-amount)+amount for v in to_rgb(color)])

def setup():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,
        'axes.labelsize':10,'axes.titleweight':'normal','axes.linewidth':.65,
        'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':9,
        'ytick.labelsize':9,'legend.fontsize':9,'text.color':INK,'axes.labelcolor':INK,
        'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'ps.fonttype':42,
        'savefig.facecolor':'white','figure.facecolor':'white'})

CONTINUOUS = LinearSegmentedColormap.from_list('water_lilac',['#F5F7F7','#CADCE2','#B6A4C8','#665B82'])
DIVERGING = LinearSegmentedColormap.from_list('water_rose',['#708FA5','#C6D9DF','#FAFAFA','#E7C8D7','#B4789C'])
