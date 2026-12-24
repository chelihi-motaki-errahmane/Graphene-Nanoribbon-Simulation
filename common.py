import warnings; warnings.filterwarnings("ignore")
import os; os.makedirs("figures", exist_ok=True); os.makedirs("results", exist_ok=True)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": .25, "figure.dpi": 130})
