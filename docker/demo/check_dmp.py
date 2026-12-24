"""Part 2: own check of the three constrained DMPs, for run_demo.py."""
import re
import shutil

import numpy as np

DT = 0.001
# limits of own_TCDMP_main.m: the stricter value of Franka Panda and Research 3
P_MAX = np.array([2.7437, 1.7628, 2.8973, -0.1518, 2.8065, 3.7525, 2.8973])
P_MIN = np.array([-2.7437, -1.7628, -2.8973, -3.0421, -2.8065, 0.5445, -2.8973])
V_MAX = np.array([2.175, 2.175, 2.175, 2.175, 2.61, 2.61, 2.61])
A_MAX = np.array([10, 7.5, 10, 10, 10, 10, 10])
# jerk limits of the Panda in the Franka documentation; the paper does not use them
J_MAX = np.array([7500, 3750, 5000, 6250, 7500, 10000, 10000])
FLIP = np.array([-1, 1, -1, 1, -1, 1, -1])
METHODS = ("tau_DMP", "TC_DMP", "Opt_DMP")


def load(folder, bag, method, kind=""):
    name = f"{bag}_{method}_joint_{kind}10l_bag_flip.csv"
    data = np.loadtxt(folder / name, delimiter=",")
    return data if method.startswith("UC") else data * FLIP


def measure(folder, bag, method, demo):
    q = load(folder, bag, method)
    v = load(folder, bag, method, "vel_")
    try:
        a = load(folder, bag, method, "acc_")
    except OSError:
        a = np.gradient(v, DT, axis=0)
    speed, acc = np.abs(v / V_MAX).max(axis=0), np.abs(a / A_MAX).max(axis=0)
    # distance of every demonstrated joint position to the nearest point of the path
    path = [np.linalg.norm(q - point, axis=1).min() for point in demo]
    inside = bool((q <= P_MAX).all() and (q >= P_MIN).all())
    return {"q": q, "time": (len(q) - 1) * DT, "pos_ok": inside, "speed": speed,
            "acc": acc, "path": float(np.mean(path)),
            "kept": inside and speed.max() <= 1 and acc.max() <= 1,
            "jerk": float(np.abs(np.diff(a, axis=0) / DT / J_MAX).max())}


def show(bag, method, m, note=""):
    print(f"[dmp] {bag} {method:9s} {m['time']:7.3f} s  position {'ok ' if m['pos_ok'] else 'OUT'}"
          f"  velocity/limit max {m['speed'].max():5.2f} mean {m['speed'].mean():4.2f}"
          f"  acceleration/limit max {m['acc'].max():5.2f} mean {m['acc'].mean():4.2f}"
          f"  path distance {m['path']:.4f} rad  jerk/limit {m['jerk']:.2f}"
          f"  limits {'kept' if m['kept'] else 'BROKEN'}{note}", flush=True)


def cost(q, demo):
    """Cost of Opt-DMP: squared distance to the demonstration at 200 phases."""
    phase = np.linspace(0, 1, 200)
    total = 0.0
    for j in range(7):
        ours = np.interp(phase, np.linspace(0, 1, len(q)), q[:, j])
        total += np.sum((ours - np.interp(phase, np.linspace(0, 1, len(demo)), demo[:, j])) ** 2)
    return total


def check_bag(repo, target, bag, run_method):
    released = repo / "Data" / "trajectories"
    ours = target / "Data" / "trajectories"
    tau = round((len(load(released, bag, "tau_DMP")) - 1) * DT / 5.0, 2)
    text = run_method(target, "Opt_DMP", bag)
    status = re.findall(r"(?m)^(solved.*|.*infeasible.*|maximum.*)$", text)
    run_method(target, "tau_DMP", bag, tau_scale=tau)
    demo = np.loadtxt(target / f"demo_{bag}.csv", delimiter=",")
    gamma = 0.65 if bag == "A" else 0.50
    while True:
        run_method(target, "TC_DMP", bag, gamma_a=gamma)
        result = measure(ours, bag, "TC_DMP", demo)
        if bag == "A" or result["kept"] or gamma > 0.95:
            break
        show(bag, "TC_DMP", result, f" (gamma_a {gamma:.2f}, raised)")
        gamma = round(gamma + 0.05, 2)
    notes = {"tau_DMP": f" (tau_scale {tau})", "TC_DMP": f" (gamma_a {gamma:.2f})",
             "Opt_DMP": f" (OSQP: {', '.join(status)})"}
    free = measure(ours, bag, "UC_TC_DMP", demo)
    show(bag, "no limits", free)
    m = {}
    for method in METHODS:
        m[method] = measure(ours, bag, method, demo)
        show(bag, method, m[method], notes[method])
    tau_m, tc, opt = (m[name] for name in METHODS)
    ok = {
        "a": not free["kept"] and all(m[name]["kept"] for name in METHODS),
        "b": abs(opt["time"] - (len(demo) - 1) / 120) < 0.01
        and opt["time"] < tc["time"] < tau_m["time"],
        "c": all(opt["speed"].mean() > o["speed"].mean() and opt["acc"].mean() > o["acc"].mean()
                 and opt["path"] > o["path"] for o in (tc, tau_m)),
    }
    close = True
    for method in METHODS:
        ref = measure(released, bag, method, demo)
        n = min(len(ref["q"]), len(m[method]["q"]))
        error = m[method]["q"][:n] - ref["q"][:n]
        rmse = float(np.sqrt(np.mean(error ** 2)))
        ratio = m[method]["time"] / ref["time"]
        close &= rmse <= 0.02 and abs(ratio - 1) <= 0.05
        extra = ""
        if method == "Opt_DMP":
            extra = f"  cost {cost(m[method]['q'], demo):.4f}, released {cost(ref['q'], demo):.4f}"
        print(f"[dmp] {bag} {method:9s} against the released file: {m[method]['time']:.3f} s and "
              f"{ref['time']:.3f} s, RMSE {rmse:.1e} rad, largest {np.abs(error).max():.1e} rad{extra}")
    if bag == "A":
        ok["d"] = bool(close)
    return ok


def check_bags(repo, target, out, bags, run_method):
    good = True
    for bag in bags:
        ok = check_bag(repo, target, bag, run_method)
        name = "C2" if bag == "A" else "C3"
        print(f"[dmp] {name} bag {bag}: "
              + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ok.items()), flush=True)
        good &= all(ok.values())
    out.mkdir(parents=True, exist_ok=True)
    shutil.copytree(target / "Data" / "trajectories", out, dirs_exist_ok=True)
    return 0 if good else 1
