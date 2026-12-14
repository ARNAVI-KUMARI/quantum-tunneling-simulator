"""
tunneling_simulator.py
----------------------
Interactive Quantum Tunneling Simulator  (GUI)

Run:   python tunneling_simulator.py
Needs: numpy, matplotlib  (tkinter ships with standard Python)
Layout:
    +--------------------------------------------------------+
    |  Title                                                  |
    |  [ potential + energy level ]                           |  <- live plot
    |  [ wavefunction  |psi|^2 and Re psi(x,t) ]              |
    +----------------+------------------+---------------------+
    |  Controls      |  Readings        |  T vs E curve       |
    +----------------+------------------+---------------------+
"""

import tkinter as tk
from tkinter import ttk

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from tunneling_physics import (solve_barrier, wavefunction, potential,
                               transmission_curve)

# ---------------------------------------------------------------- theme
BG = "#F5F7FA"
CARD = "#FFFFFF"
INK = "#1F2933"
MUTED = "#6B7785"
ACCENT = "#2563EB"      # wavefunction / primary
BARRIER = "#F59E0B"     # potential barrier
ENERGY = "#DC2626"      # particle energy
GRID = "#E3E8EF"
FONT = ("Segoe UI", 10)
FONT_B = ("Segoe UI", 10, "bold")

X_MIN, X_MAX = -3.0, 3.0           # nm, fixed so barrier changes are visible
E_RANGE, V_RANGE, A_RANGE = (0.1, 10.0), (0.5, 10.0), (0.1, 2.0)
DEFAULTS = dict(E=3.0, V0=5.0, a=0.2)
FRAME_MS = 33                      # ~30 fps


class TunnelingApp:
    def __init__(self, root: tk.Tk):
        self.root = root
        root.title("Interactive Quantum Tunneling Simulator")
        root.configure(bg=BG)
        # fit the window to the screen (laptops are often only 768 px tall)
        sw, sh = root.winfo_screenwidth(), root.winfo_screenheight()
        w, h = min(1180, sw - 40), min(800, sh - 110)
        root.geometry(f"{w}x{h}+{(sw - w) // 2}+10")
        root.minsize(860, 520)

        self.x = np.linspace(X_MIN, X_MAX, 1600)
        self.vars = {k: tk.DoubleVar(value=v) for k, v in DEFAULTS.items()}
        self.animate = tk.BooleanVar(value=True)
        self.phase = 0.0
        self._pending = None
        self.res = None
        self.psi = None

        self._style()
        self._build_header()
        self._build_bottom()      # packed to the bottom first so it is never cut off
        self._build_main_plot()   # then the graph fills whatever space remains

        self.update_all()
        self._tick()

    # ------------------------------------------------------------ styling
    def _style(self):
        s = ttk.Style()
        s.theme_use("clam")
        s.configure("TFrame", background=BG)
        s.configure("Card.TFrame", background=CARD)
        s.configure("TLabel", background=CARD, foreground=INK, font=FONT)
        s.configure("Muted.TLabel", foreground=MUTED, background=CARD, font=("Segoe UI", 9))
        s.configure("Title.TLabel", background=BG, foreground=INK, font=("Segoe UI", 17, "bold"))
        s.configure("Sub.TLabel", background=BG, foreground=MUTED, font=("Segoe UI", 10))
        s.configure("Head.TLabel", background=CARD, foreground=INK, font=FONT_B)
        s.configure("Big.TLabel", background=CARD, foreground=ACCENT, font=("Segoe UI", 26, "bold"))
        s.configure("TCheckbutton", background=CARD, font=FONT)
        s.configure("TButton", font=FONT, padding=5)
        s.configure("Horizontal.TScale", background=CARD, troughcolor=GRID)

    # ------------------------------------------------------------- layout
    def _build_header(self):
        h = ttk.Frame(self.root)
        h.pack(fill="x", padx=20, pady=(14, 4))
        ttk.Label(h, text="Quantum Tunneling Simulator", style="Title.TLabel").pack(anchor="w")
        ttk.Label(h, text="Electron incident on a rectangular potential barrier  |  "
                          "time-independent Schr\u00f6dinger equation, solved exactly",
                  style="Sub.TLabel").pack(anchor="w")

    def _card(self, parent):
        f = ttk.Frame(parent, style="Card.TFrame", padding=14)
        return f

    def _build_main_plot(self):
        card = self._card(self.root)
        card.pack(fill="both", expand=True, padx=20, pady=6)

        self.fig = Figure(figsize=(10, 4), dpi=100, facecolor=CARD)
        gs = self.fig.add_gridspec(2, 1, height_ratios=[1, 1.9], hspace=0.10,
                                   left=0.07, right=0.985, top=0.96, bottom=0.16)
        self.ax_v = self.fig.add_subplot(gs[0])
        self.ax_w = self.fig.add_subplot(gs[1], sharex=self.ax_v)

        for ax in (self.ax_v, self.ax_w):
            ax.set_facecolor(CARD)
            ax.grid(True, color=GRID, lw=0.8)
            ax.set_axisbelow(True)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color(MUTED)
            ax.tick_params(colors=MUTED, labelsize=9)

        self.ax_v.set_xlim(X_MIN, X_MAX)
        self.ax_v.set_ylim(0, 11.5)
        self.ax_v.set_ylabel("Energy (eV)", color=MUTED)
        plt_off = self.ax_v.get_xticklabels()
        for t in plt_off:
            t.set_visible(False)

        self.ax_w.set_ylim(-2.4, 4.6)
        self.ax_w.set_xlabel("Position x (nm)", color=MUTED)
        self.ax_w.set_ylabel("Wavefunction (arb. units)", color=MUTED)

        # artists that persist (data updated, never recreated)
        self.energy_line, = self.ax_v.plot([], [], color=ENERGY, lw=2, label="Particle energy E")
        self.re_line, = self.ax_w.plot([], [], color=ACCENT, lw=1.6, label="Re \u03c8(x, t)")
        self.prob_line, = self.ax_w.plot([], [], color="#0F172A", lw=1.2, ls="--",
                                         label="|\u03c8(x)|\u00b2")
        self.barrier_fill = None
        self.prob_fill = None
        self.edge_lines = [self.ax_w.axvline(0, color=BARRIER, lw=1, ls=":"),
                           self.ax_w.axvline(0, color=BARRIER, lw=1, ls=":")]

        # region labels
        for xx, name in ((-1.9, "Region I"), (0, "Region II"), (1.9, "Region III")):
            self.ax_v.text(xx, 10.4, name, ha="center", va="center", color=MUTED, fontsize=9)

        self.ax_v.legend(loc="upper right", frameon=False, fontsize=9, bbox_to_anchor=(1, 0.82))
        self.ax_w.legend(loc="upper right", frameon=False, fontsize=9, ncol=2)

        self.canvas = FigureCanvasTkAgg(self.fig, master=card)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    def _build_bottom(self):
        row = ttk.Frame(self.root)
        row.pack(side="bottom", fill="x", padx=20, pady=(6, 14))
        row.columnconfigure(0, weight=3, uniform="c")
        row.columnconfigure(1, weight=2, uniform="c")
        row.columnconfigure(2, weight=3, uniform="c")

        # ---- controls
        ctl = self._card(row)
        ctl.grid(row=0, column=0, sticky="nsew", padx=(0, 8))
        ttk.Label(ctl, text="Parameters", style="Head.TLabel").grid(row=0, column=0, columnspan=3,
                                                                     sticky="w", pady=(0, 8))
        self.val_labels = {}
        specs = (("E", "Particle energy  E", "eV", E_RANGE),
                 ("V0", "Barrier height  V\u2080", "eV", V_RANGE),
                 ("a", "Barrier width  a", "nm", A_RANGE))
        for i, (key, text, unit, (lo, hi)) in enumerate(specs, start=1):
            ttk.Label(ctl, text=text).grid(row=i, column=0, sticky="w", pady=7)
            ttk.Scale(ctl, from_=lo, to=hi, variable=self.vars[key], length=190,
                      command=lambda _v: self._schedule()).grid(row=i, column=1, padx=10)
            lab = ttk.Label(ctl, text="", width=9, anchor="e", font=FONT_B)
            lab.grid(row=i, column=2)
            self.val_labels[key] = (lab, unit)
        btns = ttk.Frame(ctl, style="Card.TFrame")
        btns.grid(row=4, column=0, columnspan=3, sticky="w", pady=(10, 0))
        ttk.Button(btns, text="Reset", command=self.reset).pack(side="left")
        ttk.Checkbutton(btns, text="Animate wave", variable=self.animate).pack(side="left", padx=14)

        # ---- readings
        rd = self._card(row)
        rd.grid(row=0, column=1, sticky="nsew", padx=8)
        ttk.Label(rd, text="Transmission probability  T", style="Head.TLabel").pack(anchor="w")
        self.T_label = ttk.Label(rd, text="", style="Big.TLabel")
        self.T_label.pack(anchor="w", pady=(2, 6))
        self.read = {}
        for key, name in (("R", "Reflection  R"), ("sum", "T + R"),
                          ("kappa", "Decay constant  \u03ba"), ("depth", "Penetration depth  1/\u03ba"),
                          ("regime", "Regime")):
            r = ttk.Frame(rd, style="Card.TFrame")
            r.pack(fill="x", pady=1)
            ttk.Label(r, text=name, style="Muted.TLabel").pack(side="left")
            v = ttk.Label(r, text="", font=FONT_B)
            v.pack(side="right")
            self.read[key] = v

        # ---- T vs E
        tc = self._card(row)
        tc.grid(row=0, column=2, sticky="nsew", padx=(8, 0))
        self.fig2 = Figure(figsize=(4, 2.0), dpi=100, facecolor=CARD)
        self.ax_t = self.fig2.add_subplot(111)
        self.fig2.subplots_adjust(left=0.15, right=0.96, top=0.88, bottom=0.25)
        ax = self.ax_t
        ax.set_facecolor(CARD)
        ax.grid(True, color=GRID, lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelsize=8)
        ax.set_xlabel("Energy E (eV)", color=MUTED, fontsize=9)
        ax.set_ylabel("T", color=MUTED, fontsize=9)
        ax.set_title("Transmission vs energy", fontsize=10, color=INK, loc="left")
        ax.set_xlim(E_RANGE[0], E_RANGE[1])
        ax.set_ylim(0, 1.05)
        self.E_grid = np.linspace(E_RANGE[0], E_RANGE[1], 300)
        self.t_curve, = ax.plot([], [], color=ACCENT, lw=1.8)
        self.t_vline = ax.axvline(0, color=BARRIER, lw=1, ls=":")
        self.t_dot, = ax.plot([], [], "o", color=ENERGY, ms=7)
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=tc)
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)

    # ------------------------------------------------------------ updates
    def _schedule(self):
        if self._pending is None:
            self._pending = self.root.after(15, self.update_all)

    def reset(self):
        for k, v in DEFAULTS.items():
            self.vars[k].set(v)
        self.update_all()

    def update_all(self):
        self._pending = None
        E, V0, a = (self.vars[k].get() for k in ("E", "V0", "a"))
        self.res = solve_barrier(E, V0, a)
        self.psi = wavefunction(self.res, self.x)
        r = self.res

        # --- potential panel
        if self.barrier_fill is not None:
            self.barrier_fill.remove()
        self.barrier_fill = self.ax_v.fill_between(self.x, 0, potential(r, self.x),
                                                   color=BARRIER, alpha=0.35, lw=0)
        self.energy_line.set_data([X_MIN, X_MAX], [E, E])
        # --- wave panel
        if self.prob_fill is not None:
            self.prob_fill.remove()
        prob = np.abs(self.psi) ** 2
        self.prob_fill = self.ax_w.fill_between(self.x, 0, prob, color=ACCENT, alpha=0.10, lw=0)
        self.prob_line.set_data(self.x, prob)
        for ln, xe in zip(self.edge_lines, (-a / 2, a / 2)):
            ln.set_xdata([xe, xe])
        self._draw_re()

        # --- T vs E panel
        self.t_curve.set_data(self.E_grid, transmission_curve(V0, a, self.E_grid))
        self.t_vline.set_xdata([V0, V0])
        self.t_dot.set_data([E], [r.T])
        self.canvas2.draw_idle()

        # --- text readouts
        for key, (lab, unit) in self.val_labels.items():
            lab.config(text=f"{self.vars[key].get():.2f} {unit}")
        self.T_label.config(text=self._fmt_T(r.T))
        self.read["R"].config(text=f"{r.R:.4f}")
        self.read["sum"].config(text=f"{r.T + r.R:.4f}")
        if r.tunneling_regime:
            self.read["kappa"].config(text=f"{r.kappa.real:.3f} nm\u207b\u00b9")
            self.read["depth"].config(text=f"{r.penetration_depth:.3f} nm")
            self.read["regime"].config(text="E < V\u2080  (tunneling)")
        else:
            self.read["kappa"].config(text="imaginary")
            self.read["depth"].config(text="\u2014")
            self.read["regime"].config(text="E \u2265 V\u2080  (over barrier)")

    @staticmethod
    def _fmt_T(T):
        """Percent for ordinary values, scientific notation (x 10^n) for tiny ones."""
        if T >= 1e-4:
            return f"{T * 100:.2f} %"
        mant, exp = f"{T:.2e}".split("e")
        sup = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")
        return f"{mant} \u00d7 10{str(int(exp)).translate(sup)}"

    def _draw_re(self):
        self.re_line.set_data(self.x, (self.psi * np.exp(-1j * self.phase)).real)
        self.canvas.draw_idle()

    def _tick(self):
        if self.animate.get():
            self.phase = (self.phase + 0.18) % (2 * np.pi)
            self._draw_re()
        self.root.after(FRAME_MS, self._tick)


def main():
    root = tk.Tk()
    TunnelingApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()