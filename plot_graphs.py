import glob
import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "DejaVu Sans"

os.makedirs("data", exist_ok=True)

summary_files = glob.glob("data/summary_L*_M*_st*.dat")
groups = {}

for path in summary_files:
    base = os.path.basename(path)
    m = re.match(r"summary_L(\d+)_M(\d+)_st(\d+)(?:_(.*))?\.dat", base)
    if not m:
        continue
    L = int(m.group(1))
    M = int(m.group(2))
    st = int(m.group(3))
    tag = m.group(4) or ""
    key = (L, M, st, tag)
    try:
        arr = np.loadtxt(path, skiprows=1)
    except Exception:
        continue
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    if arr.size == 0:
        continue
    order = np.argsort(arr[:, 0])
    arr = arr[order]
    T = arr[:, 0]
    keep = np.concatenate(([True], np.diff(T) > 1e-12))
    arr = arr[keep]
    groups[key] = arr

def compute_chi(L, T, M, M2):
    N = float(L * L)
    return (N / np.maximum(T, 1e-12)) * (M2 - M * M)

def compute_U4(M2, M4):
    denom = 3.0 * M2 * M2
    out = np.full_like(M2, np.nan, dtype=float)
    mask = denom > 1e-18
    out[mask] = 1.0 - M4[mask] / denom[mask]
    return out

def compute_C(L, T, E, E2):
    N = float(L * L)
    return (N / np.maximum(T * T, 1e-12)) * (E2 - E * E)

def savefig(name):
    path = os.path.join("data", name)
    plt.tight_layout()
    plt.savefig(path, dpi=160)
    plt.close()
    print("saved", path)

def get_group(L, M, st=200, tag=""):
    return groups.get((L, M, st, tag))

# 1. M(MCS) при T < Tc, T = Tc, T > Tc
time_files = glob.glob("data/T = *.dat")
records = []
for path in time_files:
    base = os.path.basename(path)
    m = re.match(r"T = ([0-9.]+) L = (\d+) MCS = (\d+)_st = (\d+)(?:_(.*))?\.dat", base)
    if not m:
        continue
    Tval = float(m.group(1))
    Lval = int(m.group(2))
    Mval = int(m.group(3))
    st = int(m.group(4))
    tag = m.group(5) or ""
    records.append((Tval, Lval, Mval, st, tag, path))

if records:
    Tc = 2.269185
    rec_candidates = [r for r in records if r[1] == 16 and r[2] == 20000 and r[3] == 200]

    rec_below = None
    rec_near = None
    rec_above = None

    for rec in rec_candidates:
        Tval, Lval, Mval, st, tag, path = rec
        if Tval < Tc - 0.05 and tag == "":
            if rec_below is None or abs(Tval - 2.0) < abs(rec_below[0] - 2.0):
                rec_below = rec
        if Tval > Tc + 0.05 and tag == "":
            if rec_above is None or abs(Tval - 2.5) < abs(rec_above[0] - 2.5):
                rec_above = rec
        if tag == "tc":
            rec_near = rec

    if rec_near is None:
        for rec in rec_candidates:
            Tval, Lval, Mval, st, tag, path = rec
            if rec_near is None or abs(Tval - Tc) < abs(rec_near[0] - Tc):
                rec_near = rec

    plt.figure(figsize=(10, 6))
    found_any = False
    for label, rec in [
        ("T < Tc", rec_below),
        ("T = Tc", rec_near),
        ("T > Tc", rec_above),
    ]:
        if rec is None:
            continue
        Tval, Lval, Mval, st, tag, path = rec
        d = np.loadtxt(path, skiprows=1)
        if d.ndim == 1:
            d = d.reshape(1, -1)
        steps = d[:, 0]
        m = d[:, 1]
        plt.plot(steps, m, "o-", markersize=2, label=f"{label}: T={Tval:.4f}")
        found_any = True

    if found_any:
        plt.axvline(2000, color="gray", linestyle="--", linewidth=1, label="Термализация (2000 MCS)")
        plt.xlabel("Шаги Монте-Карло, MCS")
        plt.ylabel("Намагниченность M")
        plt.title("1. Зависимость намагниченности M(MCS) от шагов Монте-Карло\nпри T < Tc, T = Tc, T > Tc (L=16, maxMCS=20000)")
        plt.grid(True)
        plt.legend()
        savefig("01_M(MCS)_pri_T_lt_Tc_T_eq_Tc_T_gt_Tc_dlya_relaksacii.png")

# 2. M(T) для L=16, maxMCS = 5000, 10000, 15000, 20000
plt.figure(figsize=(10, 6))
found = False
for Mval in [5000, 10000, 15000, 20000]:
    arr = get_group(16, Mval, 200, "")
    if arr is None:
        continue
    T, E, E2, M, M_abs, M2, M4 = [arr[:, i] for i in range(7)]
    plt.plot(T, M_abs, "o-", label=f"maxMCS={Mval}")
    found = True
if found:
    plt.xlabel("Температура T")
    plt.ylabel("<|M|>")
    plt.title("2. Зависимость намагниченности <|M|>(T) для L=16\nпри maxMCS = 5000, 10000, 15000, 20000 (static_configuration=200)")
    plt.grid(True)
    plt.legend()
    savefig("02_M(T)_L16_raznye_maxMCS_5000_10000_15000_20000.png")

# 3. M(T) для L=16, 32, 64, maxMCS=20000
plt.figure(figsize=(10, 6))
found = False
for Lval in [16, 32, 64]:
    arr = get_group(Lval, 20000, 200, "")
    if arr is None:
        continue
    T, E, E2, M, M_abs, M2, M4 = [arr[:, i] for i in range(7)]
    plt.plot(T, M_abs, "o-", label=f"L={Lval}")
    found = True
if found:
    plt.xlabel("Температура T")
    plt.ylabel("<|M|>")
    plt.title("3. Зависимость намагниченности <|M|>(T)\nдля L = 16, 32, 64 (maxMCS=20000, static_configuration=200)")
    plt.grid(True)
    plt.legend()
    savefig("03_M(T)_raznye_L_16_32_64_maxMCS_20000.png")

# 4. Chi(T) для L=16, 32, 64, maxMCS=20000
plt.figure(figsize=(10, 6))
found = False
for Lval in [16, 32, 64]:
    arr = get_group(Lval, 20000, 200, "")
    if arr is None:
        continue
    T, E, E2, M, M_abs, M2, M4 = [arr[:, i] for i in range(7)]
    chi = compute_chi(Lval, T, M, M2)
    plt.plot(T, chi, "o-", label=f"L={Lval}")
    found = True
if found:
    plt.xlabel("Температура T")
    plt.ylabel("Восприимчивость Chi(T)")
    plt.title("4. Восприимчивость Chi(T) для L = 16, 32, 64\n(maxMCS=20000, static_configuration=200)")
    plt.grid(True)
    plt.legend()
    savefig("04_Chi(T)_raznye_L_16_32_64_maxMCS_20000.png")

# 5-8. Binder U4(T): этапы сужения диапазона
stage_info = [
    ("b1", "05_U4(T)_etap1_shirokiy_diapazon_1.8-2.5_dT0.1.png",
     "5. Кумулянт Биндера U4(T): этап 1\nширокий диапазон (T=1.8..2.5, dT=0.1)"),
    ("b2", "06_U4(T)_etap2_suzhenie_dT0.01.png",
     "6. Кумулянт Биндера U4(T): этап 2\nсужение диапазона (dT=0.01)"),
    ("b3", "07_U4(T)_etap3_tochnaya_oblast_perehoda_dT0.005.png",
     "7. Кумулянт Биндера U4(T): этап 3\nточная область фазового перехода (dT=0.005)"),
]

stage_arrays = {}
for tag, fname, title in stage_info:
    plt.figure(figsize=(10, 6))
    found = False
    for Lval in [16, 32, 64]:
        arr = get_group(Lval, 20000, 200, tag)
        if arr is None:
            continue
        T, E, E2, M, M_abs, M2, M4 = [arr[:, i] for i in range(7)]
        U4 = compute_U4(M2, M4)
        plt.plot(T, U4, "o-", label=f"L={Lval}")
        stage_arrays.setdefault(tag, {})[Lval] = (T, U4)
        found = True
    if found:
        plt.xlabel("Температура T")
        plt.ylabel("Кумулянт Биндера U4(T)")
        plt.title(title)
        plt.grid(True)
        plt.legend()
        savefig(fname)

# 8. Сравнение этапов сужения в одном рисунке
available_tags = [t for t, _, _ in stage_info if t in stage_arrays and stage_arrays[t]]
if available_tags:
    ncols = len(available_tags)
    fig, axes = plt.subplots(1, ncols, figsize=(6 * ncols, 5), squeeze=False)
    for ax_idx, tag in enumerate(available_tags):
        ax = axes[0][ax_idx]
        for Lval, (T, U4) in stage_arrays[tag].items():
            ax.plot(T, U4, "o-", label=f"L={Lval}")
        stage_title = {
            "b1": "Этап 1 (dT=0.1)",
            "b2": "Этап 2 (dT=0.01)",
            "b3": "Этап 3 (dT=0.005)",
        }.get(tag, tag)
        ax.set_title(stage_title)
        ax.set_xlabel("T")
        ax.set_ylabel("U4(T)")
        ax.grid(True)
        ax.legend(fontsize=8)
    fig.suptitle("8. Кумулянт Биндера U4(T): сравнение этапов сужения диапазона фазового перехода")
    savefig("08_U4(T)_sravnenie_etapov_suzheniya_diapazona.png")

print("Готово.")
sys.exit(0)
