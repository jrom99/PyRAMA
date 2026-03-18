
from matplotlib.colors import ListedColormap
from pathlib import Path

f_path = Path(__file__).resolve().parent

RAMA_PREFERENCES = {
    "General": {
        "file": f_path / 'data' / 'pref_general.data',
        "cmap": ListedColormap(['#FFFFFF', '#B3E8FF', '#7FD9FF']),
        "bounds": [0, 0.0005, 0.02, 1],
    },
    "GLY": {
        "file": f_path / 'data' / 'pref_glycine.data',
        "cmap": ListedColormap(['#FFFFFF', '#FFE8C5', '#FFCC7F']),
        "bounds": [0, 0.002, 0.02, 1],
    },
    "PRO": {
        "file": f_path / 'data' / 'pref_proline.data',
        "cmap": ListedColormap(['#FFFFFF', '#D0FFC5', '#7FFF8C']),
        "bounds": [0, 0.002, 0.02, 1],
    },
    "PRE-PRO": {
        "file": f_path / 'data' / 'pref_preproline.data',
        "cmap": ListedColormap(['#FFFFFF', '#B3E8FF', '#7FD9FF']),
        "bounds": [0, 0.002, 0.02, 1],
    }
}
