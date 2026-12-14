"""Charts for PROGRESS.md and DIVULGACION.md.

Run `python progress/figures.py`; edit freely on your own branch.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path(__file__).resolve().parent


def motivation() -> None:
    """The D = 4 intuition from docs/origin/conversacion-original.md (motivation, not a result)."""
    labels = [
        "Cuerda bosónica\n1 − (D−2)/24",
        "Supercuerda (primo 2)\n½ − (D−2)(1/24+1/48)",
        "Primos 2 y 3\n⅙ − (D−2)(1/24+1/48+1/72+1/144)",
    ]
    dims = [26, 10, 4]
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=150)
    bars = ax.bar(range(3), dims, color=["#6b7280", "#2563eb", "#dc2626"], width=0.6)
    for bar, d in zip(bars, dims, strict=True):
        ax.text(bar.get_x() + bar.get_width() / 2, d + 0.6, f"D = {d}",
                ha="center", fontsize=12, fontweight="bold")
    ax.set_xticks(range(3), labels, fontsize=8)
    ax.set_ylabel("Dimensión crítica D")
    ax.set_ylim(0, 30)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Motivación: el mismo patrón con los primos 2 y 3 lleva de 26 a 10 a 4",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "motivation.png")
    plt.close(fig)


def divisor_rule() -> None:
    """D(N) = 2 + 24/sigma(N) for N = 1..30, integer values highlighted.

    See notes/prime-intercept-rule.md.
    """
    from sympy import divisor_sigma

    ns = list(range(1, 31))
    ds = [2 + 24 / int(divisor_sigma(n)) for n in ns]
    is_int = [24 % int(divisor_sigma(n)) == 0 for n in ns]
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=150)
    ax.axhline(4, color="#dc2626", lw=1, ls="--")
    ax.axhline(2, color="#9ca3af", lw=1, ls=":")
    ax.scatter([n for n, i in zip(ns, is_int, strict=True) if not i],
               [d for d, i in zip(ds, is_int, strict=True) if not i], s=14, color="#9ca3af",
               label="D no entero")
    ax.scatter([n for n, i in zip(ns, is_int, strict=True) if i],
               [d for d, i in zip(ds, is_int, strict=True) if i], s=36, color="#2563eb",
               label="D entero (σ(N) divide a 24)")
    for n, d, i in zip(ns, ds, is_int, strict=True):
        if i:
            ax.annotate(f"N={n}", (n, d), textcoords="offset points", xytext=(4, 4), fontsize=7)
    ax.set_xlabel("N (término inicial 1/N; denominadores 24·d, d divide a N)")
    ax.set_ylabel("D(N) = 2 + 24/σ(N)")
    ax.set_ylim(0, 28)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("D = 4 aparece en N = 6 y en N = 11; el mínimo entero es D = 3", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "divisor-rule.png")
    plt.close(fig)


def permutation_6a() -> None:
    """The 24 transverse bosons permuted with cycle shape 1^2 2^2 3^2 6^2 (M24 class 6A)."""
    from matplotlib.patches import FancyArrowPatch

    cycles = [1, 2, 3, 6]
    colors = {1: "#111827", 2: "#2563eb", 3: "#16a34a", 6: "#dc2626"}
    labels = {1: "fijo: X^i\n−1/24", 2: "ciclo 2\n−1/48", 3: "ciclo 3\n−1/72", 6: "ciclo 6\n−1/144"}
    fig, ax = plt.subplots(figsize=(8, 3.4), dpi=150)
    for row, name in enumerate(["dirección i = 1", "dirección i = 2"]):
        y = 1.6 - 1.4 * row
        ax.text(-0.6, y, name, ha="right", va="center", fontsize=9)
        x = 0.0
        for d in cycles:
            xs = [x + j for j in range(d)]
            ax.scatter(xs, [y] * d, s=60, color=colors[d], zorder=3)
            for j in range(d):
                a, b = xs[j], xs[(j + 1) % d]
                if d == 1:
                    continue
                rad = -0.5 if b > a else -0.25
                ax.add_patch(FancyArrowPatch((a, y), (b, y), connectionstyle=f"arc3,rad={rad}",
                                             arrowstyle="-|>", mutation_scale=8,
                                             color=colors[d], lw=1))
            if row == 0:
                ax.text(x + (d - 1) / 2, y + 0.75, labels[d], ha="center", fontsize=8,
                        color=colors[d])
            x += d + 0.8
    ax.set_xlim(-3.2, 15)
    ax.set_ylim(-0.6, 2.9)
    ax.axis("off")
    ax.set_title("6A = 1²2²3²6²: 2 hebras fijas (D − 2 = 2) y ½ + ⅓ + ⅙ = 1 en los ciclos largos",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "permutation-6a.png")
    plt.close(fig)


def leech_6a() -> None:
    """Weight-one currents of the two 6A orbifolds of the Leech theory, by twisted sector.

    Computed with src/strings4d/leech_orbifold.py (tests/test_leech_orbifold.py).
    """
    import sys

    sys.path.insert(0, str(OUT.parent / "src"))
    from strings4d.leech_orbifold import SixAOrbifold, weight_one_summary

    plain = weight_one_summary(SixAOrbifold.build())
    deep = weight_one_summary(SixAOrbifold.build(h_lambda=[5, 1, 3, 4, 2, 5, 4, 0]))
    sectors = range(6)
    # plain lift: every current is a Cartan current (charge 0)
    plain_counts = [0] * 6
    ch = SixAOrbifold.build().invariant_character(by_sector=True)
    for (a, ex, _c), v in ch.items():
        if ex == 0:
            plain_counts[a] += round(v.real)
    assert sum(plain_counts) == plain["dim"] == 24
    names = ["A₅ (nivel 6)", "C₂ (nivel 3)", "A₁ (nivel 2)"]
    colors = ["#dc2626", "#16a34a", "#2563eb"]
    stacks = [[0] * 6 for _ in names]
    for (a, _c), k in zip(deep["roots"], deep["root_component"], strict=True):
        stacks[k][a] += 1
    cartan = [deep["charge0"]] + [0] * 5

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), dpi=150, sharey=True)
    ax = axes[0]
    ax.bar(sectors, plain_counts, color="#6b7280", width=0.6)
    for x, n in zip(sectors, plain_counts, strict=True):
        ax.text(x, n + 0.3, str(n), ha="center", fontsize=8)
    ax.set_title("Giro 6A simple: 24 corrientes abelianas\n(vuelve la teoría de Leech)", fontsize=9)
    ax = axes[1]
    bottom = [0] * 6
    ax.bar(sectors, cartan, color="#111827", width=0.6, label="Cartan (rango 8)")
    bottom = list(cartan)
    for name, col, st in zip(names, colors, stacks, strict=True):
        ax.bar(sectors, st, bottom=bottom, color=col, width=0.6, label=name)
        bottom = [b + s for b, s in zip(bottom, st, strict=True)]
    for x, n in zip(sectors, bottom, strict=True):
        ax.text(x, n + 0.3, str(n), ha="center", fontsize=8)
    ax.set_title("Con desplazamiento h: 48 corrientes\nA₅,₆ ⊕ C₂,₃ ⊕ A₁,₂  (1/6 + 1/3 + 1/2 = 1)",
                 fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="upper left", ncol=2)
    ax.set_ylim(0, 14)
    for ax in axes:
        ax.set_xticks(list(sectors), ["sin giro", "g", "g²", "g³", "g⁴", "g⁵"], fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("corrientes (estados de peso 1)")
    fig.tight_layout()
    fig.savefig(OUT / "leech-6a.png")
    plt.close(fig)


def spacetime_test() -> None:
    """Currents that survive when the two fixed strands become spacetime (neutral along F).

    Numbers from notes/leech-spacetime-test.md (S8, S9); the deep-hole value is tested in
    tests/test_leech_spacetime.py.
    """
    labels = ["Desplazamiento «agujero\nprofundo» (A5,6+C2,3+A1,2)",
              "Desplazamientos\northogonales (muestra)"]
    total = [48, 48]
    neutral = [8, 38]
    fig, ax = plt.subplots(figsize=(7, 3.2), dpi=150)
    ax.barh(labels, total, color="#d0d4dc", label="corrientes de la teoría c = 24")
    ax.barh(labels, neutral, color="#2b6cb0",
            label="sobreviven si las 2 hebras fijas son espacio-tiempo")
    for i, n in enumerate(neutral):
        ax.text(n + 0.8, i, f"{n} de 48", va="center")
    ax.set_xlim(0, 52)
    ax.set_xlabel("corrientes (simetrías gauge internas)")
    ax.legend(loc="lower right", fontsize=7, frameon=False)
    ax.set_title("El álgebra grande vive casi entera a lo largo de las direcciones externas",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "spacetime-test.png")
    plt.close(fig)


def z6ii_chiral() -> None:
    """Chiral spectrum of the class-2 Z6-II model with an order-3 shift and its anomaly balance.

    Numbers from notes/z6ii-chirality.md (R2, R5, S3), tested in tests/test_z6ii_chirality.py and
    tests/test_z6ii_g3.py. The anomaly is in units of the cubic tensor of one triplet per plane.
    """
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.5, 3.2), dpi=150)
    sectors = ["sector g\n(giro ⅙)", "sector g²\n(giro ⅓)", "sector g³\n(giro ½)"]
    net = [81, 0, 9]
    a1.bar(sectors, net, color="#257de0", width=0.55)
    for i, n in enumerate(net):
        a1.text(i, n + 2, ["3 × 27", "0", "9"][i], ha="center", fontsize=8, color="#191919")
    a1.set_ylim(0, 95)
    a1.set_ylabel("partículas quirales netas", fontsize=8)
    a1.set_title("Materia quiral por sector", fontsize=9)
    planes = ["plano 1", "plano 2", "plano 3"]
    x = range(3)
    a2.bar([i - 0.17 for i in x], [27] * 3, width=0.3, color="#257de0", label="sector g")
    a2.bar([i + 0.17 for i in x], [-27] * 3, width=0.3, color="#f47230", label="sector g³")
    a2.axhline(0, color="#666666", lw=0.8)
    a2.set_xticks(list(x), planes)
    a2.set_ylim(-35, 42)
    a2.set_ylabel("anomalía cúbica (unidades de un triplete)", fontsize=7)
    a2.set_title("Las anomalías se cancelan: 27 − 27 = 0", fontsize=9)
    a2.legend(fontsize=7, frameon=False, loc="upper center", ncol=2)
    for ax in (a1, a2):
        ax.tick_params(labelsize=7)
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "z6ii-chiral.png")
    plt.close(fig)


def e8_star() -> None:
    """Extended E8 diagram T(2,3,6) with its marks; removing the centre (mark 6) leaves
    SU(2) x SU(3) x SU(6) (notes/niemeier-e6-z6ii.md §3j)."""
    fig, ax = plt.subplots(figsize=(6.4, 2.6), dpi=150)
    arms = [("SU(2)", "#2563eb", [(0, 1)], [3]),
            ("SU(3)", "#16a34a", [(-1, 0), (-2, 0)], [4, 2]),
            ("SU(6)", "#dc2626", [(1, 0), (2, 0), (3, 0), (4, 0), (5, 0)], [5, 4, 3, 2, 1])]
    for name, col, pts, marks in arms:
        prev = (0, 0)
        for (x, y), mk in zip(pts, marks, strict=True):
            ax.plot([prev[0], x], [prev[1], y], color="#9ca3af", lw=1.5, zorder=1)
            ax.scatter([x], [y], s=260, color=col, zorder=3)
            ax.text(x, y, str(mk), color="white", ha="center", va="center", fontsize=8,
                    fontweight="bold", zorder=4)
            prev = (x, y)
        lx, ly = pts[-1]
        ax.text(lx + (0.45 if lx > 0 else -0.45 if lx < 0 else 0.0), ly + (0.35 if ly else 0.0),
                name, color=col, ha="center", va="center", fontsize=9)
    ax.scatter([0], [0], s=320, color="#111827", zorder=3)
    ax.text(0, 0, "6", color="white", ha="center", va="center", fontsize=9, fontweight="bold",
            zorder=4)
    ax.text(1.5, 1.05, "brazos (con el centro): 2, 3 y 6\n1/2 + 1/3 + 1/6 = 1  ⇒  diagrama afín",
            fontsize=8, color="#374151", ha="left", va="center")
    ax.set_title("E8 extendido = T(2,3,6): el único nodo de marca 6", fontsize=10)
    ax.set_xlim(-3, 6)
    ax.set_ylim(-0.6, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(OUT / "e8-star.png")
    plt.close(fig)


if __name__ == "__main__":
    motivation()
    divisor_rule()
    permutation_6a()
    leech_6a()
    spacetime_test()
    z6ii_chiral()
    e8_star()
