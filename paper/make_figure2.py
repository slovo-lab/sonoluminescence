"""Figure 1 of the second preprint: photons per flash against water temperature."""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
T = [2.5, 20.0, 33.0]
EXP = [4.4e6, 5.3e5, 1.2e4]                 # Barber et al., digitised from Fig. 1 of ref. [3]
HOMO = [1.9e6, 1.1e4, 45]                   # uniform-pressure model, nominal transport
C1 = [6.0e4, 1.2e3, 72]                     # compressible, N = 400, nominal diffusivity
C2 = [5.0e5, 2.3e4, 510]                    # compressible, N = 400, diffusivity x2 (2.5 C: geometric centre)
C2_RANGE = (2.4e5, 1.05e6)                  # 2.5 C: spread over grids and viscous term
BLUE, LIGHT, INK, INK2, GRID = "#257de0", "#8fbdf0", "#1f1f1f", "#6b6b6b", "#e6e6e6"
LAB = {"en": dict(x="Water temperature, °C", y="Photons per flash", exp="experiment", homo="uniform-pressure model",
                  c1="compressible model", c2="compressible model,\nvapour diffusivity ×2", rng="not converged:\nrange over grids"),
       "ru": dict(x="Температура воды, °C", y="Фотонов за вспышку", exp="эксперимент", homo="модель с однородным давлением",
                  c1="сжимаемая модель", c2="сжимаемая модель,\nдиффузия пара ×2", rng="нет сходимости:\nразброс по сеткам")}

for lang in ("en", "ru"):
    L = LAB[lang]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(T, EXP, "-o", color=INK, lw=2, ms=8, zorder=5)
    ax.plot(T, HOMO, "--s", color=INK2, lw=2, ms=8, mfc="white", mew=2)
    ax.plot(T, C2, "-D", color=LIGHT, lw=2, ms=8)
    ax.plot(T, C1, "-^", color=BLUE, lw=2, ms=9)
    ax.plot([T[0], T[0]], C2_RANGE, color=LIGHT, lw=6, alpha=0.6, solid_capstyle="round", zorder=1)
    ax.set_yscale("log"); ax.set_ylim(20, 2e7); ax.set_xlim(0, 47)
    ax.set_xticks(T); ax.set_xticklabels(["2.5" if lang == "en" else "2,5", "20", "33"])
    ax.set_xlabel(L["x"], color=INK); ax.set_ylabel(L["y"], color=INK)
    for txt, y, col in ((L["exp"], EXP[2], INK), (L["c2"], C2[2] * 1.15, INK), (L["c1"], C1[2] * 1.5, INK), (L["homo"], HOMO[2] * 0.75, INK)):
        ax.text(34.2, y, txt, va="center", ha="left", fontsize=9.5, color=col)
    ax.text(3.4, 1.25e5, L["rng"], fontsize=8.5, color=INK2, va="center")
    ax.grid(axis="y", color=GRID, lw=1); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)
    fig.tight_layout()
    fig.savefig(HERE / f"fig2_{lang}.png", dpi=160)
