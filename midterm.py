# CHSH test with my own analyser angles  (EEE 6516 midterm, family C)
# Swajan Sitho Paul, 0426062310
# my set: Bell state |Psi->, Bob at +-3pi/8, 4000 shots, seed 87735, p = 0.02
#
# usage: python midterm.py      (needs eee6516_helpers.py beside it)
# output -> console (all numbers of the report), plots -> figures/
# kets and bit strings are written q0 q1 (Alice first), as in the textbook
# seed bookkeeping: 87735 for the first Aer run, one more for each next run

from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
from matplotlib.patches import Circle
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit import Parameter
from qiskit.quantum_info import Statevector

import eee6516_helpers as hp

plt.rcParams.update({"font.size": 8, "legend.fontsize": 6.5,
                     "axes.grid": True, "grid.alpha": 0.3})
GREEN, RED, PURPLE = "tab:green", "tab:red", "tab:purple"

# issued parameters
STUDENT_ID = "0426062310"
PAIR = "Psi-"
B_MINE = 3 * np.pi / 8
N_SHOTS = 4000
FIRST_SEED = 87735
P_RATE = 0.02

a = (0, np.pi / 2)                          # Alice: a0, a1
sign = ((1, 1), (1, -1))                    # S = E00 + E01 + E10 - E11

OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)

_seed = FIRST_SEED


def next_seed():                            # 87735, 87736, ...
    global _seed
    _seed += 1
    return _seed - 1


def settings(b):                            # (label, a, b', sign) in sheet order
    bob = (b, -b)
    return [(f"a{i},b{j}", a[i], bob[j], sign[i][j])
            for i in range(2) for j in range(2)]


def save(fig, name):                        # vector copy for LaTeX, png to look at
    fig.savefig(OUT / (name + ".pdf"))
    fig.savefig(OUT / (name + ".png"), dpi=200)
    plt.close(fig)


# 1. hand result (my derivation, appendix)
def E_hand(ta, tb):
    return -np.cos(ta - tb)


def S_hand(b):
    return -2 * (np.cos(b) + np.sin(b))


# 2. circuits
def psi_minus():
    qc = QuantumCircuit(2)
    qc.h(0)                                 # (|00> + |10>)/sqrt2
    qc.cx(0, 1)                             # |Phi+>
    qc.x(1)                                 # |Psi+> = (|01> + |10>)/sqrt2
    qc.z(0)                                 # |Psi-> = (|01> - |10>)/sqrt2
    return qc


def chsh_circuit(ta, tb, measured=True):
    qc = psi_minus()
    qc.barrier()
    qc.ry(-ta, 0)                           # Ry(-t) maps the A(t) axis to Z
    qc.ry(-tb, 1)                           # (also when t = 0 -> 6 gates always)
    if measured:
        qc.measure_all()
    return qc


def E_from_probs(probs):                    # <Z x Z> = P(same) - P(different)
    return sum(p if k[0] == k[1] else -p for k, p in probs.items())


def E_exact(ta, tb, r=0.0):                 # exact noisy E, no shot noise
    return E_from_probs(hp.exact_probabilities(chsh_circuit(ta, tb, False), r))


def S_exact(b, r):
    return sum(s * E_exact(ta, tb, r) for _, ta, tb, s in settings(b))


def draw_circuit():                         # Figure 1, symbolic angles a and b
    ta, tb = Parameter("a"), Parameter("b")
    qc = QuantumCircuit(QuantumRegister(1, "alice"), QuantumRegister(1, "bob"),
                        ClassicalRegister(2, "c"))
    qc.compose(chsh_circuit(ta, tb, False), inplace=True)
    qc.measure([0, 1], [0, 1])
    white = ["#FFFFFF", "#000000"]
    style = {"name": "bw", "linecolor": "#000000", "creglinecolor": "#000000",
             "displaycolor": {g: white for g in ("h", "x", "z", "ry", "measure")}}
    with plt.rc_context({"font.family": "STIXGeneral", "mathtext.fontset": "stix"}):
        fig = qc.draw(output="mpl", style=style, cregbundle=False,
                      plot_barriers=False, initial_state=False)
        ax = fig.axes[0]
        for p in ax.patches:                # CNOT target as in the handout:
            if isinstance(p, Circle) and p.get_radius() > 0.15:   # open circle
                p.set_facecolor("#FFFFFF")
                x0, y0 = p.center
                r = p.get_radius()
                for ln in ax.lines:         # with a black plus across it
                    if to_hex(ln.get_color()) == "#ffffff":
                        ln.set_color("#000000")
                        if ln.get_xdata()[0] == ln.get_xdata()[1]:
                            ln.set_ydata([y0 - r, y0 + r])
                        else:
                            ln.set_xdata([x0 - r, x0 + r])
        for t in ax.texts:                  # wire labels
            if t.get_text() == "${alice}$":
                t.set_text(r"$q_0$ (Alice)")
            elif t.get_text() == "${bob}$":
                t.set_text(r"$q_1$ (Bob)")
        fig.savefig(OUT / "circuit.pdf", bbox_inches="tight")
        fig.savefig(OUT / "circuit.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# 3. sampled run of the four settings
def run_chsh(b, shots, r=0.0, show=False):
    res = {"E": [], "se": [], "seeds": []}
    S = 0.0
    for lab, ta, tb, s in settings(b):
        seed = next_seed()
        counts = hp.run_counts(chsh_circuit(ta, tb), shots, seed, r)
        E, n = hp.expectation_from_counts(counts, [0, 1])
        E_pred = E_hand(ta, tb) if r == 0 else E_exact(ta, tb, r)
        res["E"].append(E)
        res["se"].append(hp.se_expectation(E_pred, n))   # SE from the prediction
        res["seeds"].append(seed)
        S += s * E
        if show:
            print(f"    ({lab}) seed {seed}  counts {counts}")
    res["S"] = S
    res["se_S"] = hp.se_sum(*res["se"])     # independent runs: add the squared SEs
    return res


def task1():
    print("\n[Task 1] hand formula E(a,b) = -cos(a-b),  S(b) = -2(cos b + sin b)")
    for lab, ta, tb, _ in settings(B_MINE):
        E = E_hand(ta, tb)
        print(f"  E({lab}) = {E:+.6f}   P(same) = {(1 + E) / 2:.6f}")
    S = S_hand(B_MINE)
    se = hp.se_sum(*[hp.se_expectation(E_hand(ta, tb), N_SHOTS)
                     for _, ta, tb, _ in settings(B_MINE)])
    print(f"  S(3pi/8) = {S:+.6f},  |S|-2 = {abs(S) - 2:.6f},"
          f"  |S|/(2sqrt2) = {abs(S) / (2 * np.sqrt(2)):.6f}")
    print(f"  predicted SE(S) at N={N_SHOTS}: {se:.5f}"
          f"  -> expected (|S|-2)/SE = {(abs(S) - 2) / se:.1f}")


def task2():
    print("\n[Task 2] circuits and exact check (Statevector, textbook order)")
    psi = Statevector(psi_minus()).reverse_qargs().data    # index = q0q1 in binary
    for idx, amp in enumerate(psi):
        if abs(amp) > 1e-12:
            print(f"  <{idx:02b}|pair> = {amp.real:+.6f}  (imag {amp.imag:+.0e})")

    for lab, ta, tb, _ in settings(B_MINE):             # one drawing per setting
        name = "circuit_" + lab.replace(",", "") + ".txt"
        (OUT / name).write_text(str(chsh_circuit(ta, tb).draw(output="text")),
                                encoding="utf-8")
    print("  text drawings of the 4 circuits -> figures/circuit_*.txt")
    draw_circuit()

    S_sv = 0.0
    for lab, ta, tb, s in settings(B_MINE):
        sv = Statevector(chsh_circuit(ta, tb, False)).reverse_qargs()
        probs = sv.probabilities_dict()
        E = E_from_probs(probs)
        S_sv += s * E
        shown = {str(k): round(float(v), 6) for k, v in probs.items()}
        print(f"  ({lab}) P = {shown}  E_sv = {E:+.6f}"
              f"  E_hand = {E_hand(ta, tb):+.6f}"
              f"  diff = {E - E_hand(ta, tb):+.1e}")
    print(f"  S_sv = {S_sv:+.6f}   S_hand = {S_hand(B_MINE):+.6f}"
          f"   diff = {S_sv - S_hand(B_MINE):+.1e}")


def task3():
    print(f"\n[Task 3] sampled run at b = 3pi/8, N = {N_SHOTS}, p = 0")
    res = run_chsh(B_MINE, N_SHOTS, show=True)
    for (lab, ta, tb, _), E, se in zip(settings(B_MINE), res["E"], res["se"]):
        E0 = E_hand(ta, tb)
        print(f"  E({lab}) = {E:+.4f} +/- {se:.4f}   predicted {E0:+.4f}"
              f"   z = {hp.z_score(E, E0, se):+.2f}")
    S, se_S, S0 = res["S"], res["se_S"], S_hand(B_MINE)
    print(f"  S = {S:+.4f} +/- {se_S:.4f}   predicted {S0:+.4f}"
          f"   z = {hp.z_score(S, S0, se_S):+.2f}   seeds {res['seeds']}")
    print(f"  |S| exceeds 2 by {(abs(S) - 2) / se_S:.1f} standard errors")

    print(f"\n  b scan, b = k pi/8, N = {N_SHOTS} per setting, p = 0")
    scan = []
    for k in range(7):
        b = k * np.pi / 8
        rk = run_chsh(b, N_SHOTS)
        Sp = S_hand(b)
        zero = [lab for (lab, *_), se in zip(settings(b), rk["se"]) if se == 0]
        note = f"  (zero spread predicted for {zero})" if zero else ""
        print(f"  k={k}: S = {rk['S']:+.4f} +/- {rk['se_S']:.4f}  predicted "
              f"{Sp:+.4f}  z = {hp.z_score(rk['S'], Sp, rk['se_S']):+.2f}  "
              f"(|S|-2)/SE = {(abs(rk['S']) - 2) / rk['se_S']:+.1f}  "
              f"seeds {rk['seeds']}{note}")
        for (lab, *_), E in zip(settings(b), rk["E"]):
            if lab in zero:                 # SE = 0: look at the value itself
                print(f"         observed E({lab}) = {E:+.4f}")
        scan.append((b, rk["S"], rk["se_S"]))

    x = np.linspace(0, 2 * np.pi, 400)
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.plot(x, S_hand(x), lw=1.2, color=GREEN, label=r"$S(b)=-2(\cos b+\sin b)$")
    ax.errorbar([s[0] for s in scan], [s[1] for s in scan],
                yerr=[s[2] for s in scan], fmt="o", ms=4, capsize=3,
                color=RED, label=rf"sampled $\hat S$, $N={N_SHOTS}$")
    for y in (2, -2):
        ax.axhline(y, color="0.5", ls="--", lw=0.8)       # classical bound
    for y in (2 * np.sqrt(2), -2 * np.sqrt(2)):
        ax.axhline(y, color="0.7", ls=":", lw=0.8)        # Tsirelson
    ax.axvline(B_MINE, color=PURPLE, ls=":", lw=1, label=r"issued $b=3\pi/8$")
    ax.set_xlim(0, 2 * np.pi)
    ax.set_xticks(np.arange(0, 2 * np.pi + 0.01, np.pi / 4))
    ax.set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$",
                        r"$5\pi/4$", r"$3\pi/2$", r"$7\pi/4$", r"$2\pi$"])
    ax.set_xlabel("Bob's angle $b$ (rad)")
    ax.set_ylabel("$S$")
    ax.legend(loc="lower center", bbox_to_anchor=(0.66, 0.02))
    fig.tight_layout()
    save(fig, "S_vs_b")


def error_vs_N():
    print("\n[Task 3] error of S against N at b = 3pi/8, p = 0")
    S0 = S_hand(B_MINE)
    Ns, errs, ses = [100, 1000, 10000], [], []
    for N in Ns:
        res = run_chsh(B_MINE, N)
        errs.append(abs(res["S"] - S0))
        ses.append(res["se_S"])
        print(f"  N={N:>5}: S = {res['S']:+.4f} +/- {res['se_S']:.4f}  "
              f"|S - S_pred| = {errs[-1]:.4f} ({errs[-1] / res['se_S']:.2f} SE)"
              f"  seeds {res['seeds']}")
    n = np.logspace(2, 4, 60)               # SE(S) = sqrt(2/N) at every b
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.loglog(Ns, errs, "o", color=RED, label=r"$|\hat S-S_\mathrm{pred}|$")
    ax.loglog(n, np.sqrt(2 / n), "-", color=GREEN,
              label=r"predicted SE $=\sqrt{2/N}$")
    ax.set_xlabel("shots $N$ per setting")
    ax.set_ylabel(r"$|\hat S-S_\mathrm{pred}|$")
    ax.legend()
    fig.tight_layout()
    save(fig, "error_vs_N")


# 4. noise
def crossing(rates, absS):
    # rate where |S| comes down to 2; straight line between the two grid
    # points on either side.  None if there was no violation to begin with
    if absS[0] < 2 - 1e-9:
        return None
    i = int(np.argmax(absS <= 2))           # first grid point at or below 2
    if absS[i] > 2:                         # never reaches 2 on this grid
        return None
    if i == 0:
        return rates[0]
    return float(np.interp(2, [absS[i], absS[i - 1]], [rates[i], rates[i - 1]]))


def task4():
    rates = [0.0, P_RATE / 2, P_RATE, 2 * P_RATE]
    print(f"\n[Task 4] S at b = 3pi/8 against error rate, N = {N_SHOTS}")
    samp = []
    for r in rates:
        res = run_chsh(B_MINE, N_SHOTS, r)
        Sx = S_exact(B_MINE, r)
        print(f"  r={r:.3f}: S = {res['S']:+.4f} +/- {res['se_S']:.4f}  "
              f"exact {Sx:+.4f}  z = {hp.z_score(res['S'], Sx, res['se_S']):+.2f}"
              f"  (|S|-2)/SE = {(abs(res['S']) - 2) / res['se_S']:+.1f}"
              f"  seeds {res['seeds']}")
        samp.append((r, res["S"], res["se_S"]))

    grid = [round(0.02 * i, 2) for i in range(9)]       # 0, 0.02, ..., 0.16
    exact = np.array([S_exact(B_MINE, r) for r in grid])
    S_abs = np.abs(exact)
    print("  exact sweep (exact_probabilities, no shots), b = 3pi/8")
    print("     r        S       |S|/|S(r=0)|   |S| lost   ratio to r-0.02")
    for i, r in enumerate(grid):
        lost = "" if i == 0 else f"{S_abs[i-1] - S_abs[i]:9.4f}"
        ratio = "" if i == 0 else f"{S_abs[i] / S_abs[i-1]:12.4f}"
        print(f"   {r:.2f}  {exact[i]:+.5f}  {S_abs[i] / S_abs[0]:10.4f}  "
              f"{lost:>9}  {ratio:>12}")
    rc = crossing(grid, S_abs)
    print("  |S| = 2 at r ~ " + ("none in [0, 0.16]" if rc is None else f"{rc:.4f}"))

    print("  same crossing for every scan angle (exact):")   # used in sec. 6
    for k in range(7):
        b = k * np.pi / 8
        s = np.abs([S_exact(b, r) for r in grid])
        c = crossing(grid, s)
        print(f"    b = {k}pi/8: |S(0)| = {s[0]:.4f}  crossing "
              + ("none" if c is None else f"r ~ {c:.4f}"))

    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.axhspan(2, 2.75, color=GREEN, alpha=0.08, lw=0)   # region |S| > 2
    ax.text(0.155, 2.62, "CHSH violated", ha="right", fontsize=7, color="0.3")
    ax.text(0.155, 1.88, "no violation", ha="right", fontsize=7, color="0.3")
    ax.axhline(2, color="0.4", ls="--", lw=0.8)
    ax.plot(grid, S_abs, "-o", ms=2.5, lw=1.2, color=GREEN,
            label="exact (no shot noise)")
    ax.errorbar([s[0] for s in samp], [abs(s[1]) for s in samp],
                yerr=[s[2] for s in samp], fmt="D", ms=3.5, capsize=3,
                color=RED, label=rf"Aer samples, $N={N_SHOTS}$")
    if rc is not None:
        ax.annotate(rf"$r\approx{rc:.3f}$", xy=(rc, 2), xytext=(rc + 0.025, 2.3),
                    fontsize=7, color=PURPLE,
                    arrowprops=dict(arrowstyle="->", color=PURPLE, lw=0.8))
    ax.set_ylim(0.9, 2.75)
    ax.set_xlabel("gate error rate $r$")
    ax.set_ylabel(r"$|S|$ at $b=3\pi/8$")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "S_vs_noise")


if __name__ == "__main__":
    hp.print_environment(seed=FIRST_SEED)
    print(f"Matplotlib  {matplotlib.__version__}")
    print(f"{STUDENT_ID} | family C | {PAIR} | b = 3pi/8 | "
          f"N = {N_SHOTS} | p = {P_RATE}")
    print("all keys below are q0 q1 (Alice's bit first)")
    task1()
    task2()
    task3()
    error_vs_N()
    task4()
    last = next_seed() - 1
    print(f"\n{last - FIRST_SEED + 1} Aer runs, seeds {FIRST_SEED} to {last}")
    print("plots written to the figures folder beside this file")
