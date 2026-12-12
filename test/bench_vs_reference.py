#!/usr/bin/env python3
"""Reference comparison: BIEVR vs GICP / point-to-plane ICP / KISS-ICP.

The cases are produced by ``dump_pairs`` (a C++ program in this directory), which
writes the target cloud, the source cloud, the ground-truth relative pose, the
initial guesses and BIEVR's own result for those guesses into a binary file. This
script then runs two *independent reference implementations* on exactly the same
bytes:

* ``small_gicp`` 1.x (Koide et al.) - ``GICP`` (plane-to-plane, Segal et al.
  2009) and ``PLANE_ICP`` (point-to-plane), both seeded with the same initial
  guess as BIEVR.
* ``kiss-icp`` 1.x (Vizzo et al. 2023) - the official package. KISS-ICP is a
  scan-to-local-map odometry filter and does not accept an initial guess, so its
  result is compared in the "no prior" row only.

Install the references with::

    pip install small-gicp kiss-icp numpy

Usage::

    ./dump_pairs /tmp/bench_pairs
    python3 test/bench_vs_reference.py /tmp/bench_pairs > /tmp/comparison.md
"""

import glob
import math
import os
import sys
import time

import numpy as np

INIT_NAMES = ["0.5 m / 5 deg", "1.0 m / 10 deg", "no prior"]


def read_case(path):
    with open(path, "rb") as handle:
        raw = handle.read()
    nT, nM, n_init = np.frombuffer(raw, dtype=np.int32, count=3)
    offset = 12
    target = np.frombuffer(raw, dtype=np.float64, count=3 * nT, offset=offset).reshape(3, nT)
    offset += 8 * 3 * nT
    source = np.frombuffer(raw, dtype=np.float64, count=3 * nM, offset=offset).reshape(3, nM)
    offset += 8 * 3 * nM
    T_gt = np.frombuffer(raw, dtype=np.float64, count=16, offset=offset).reshape(4, 4)
    offset += 8 * 16
    inits = np.frombuffer(raw, dtype=np.float64, count=16 * n_init, offset=offset).reshape(
        n_init, 4, 4
    )
    offset += 8 * 16 * n_init
    iT = np.frombuffer(raw, dtype=np.float64, count=nT, offset=offset)
    offset += 8 * nT
    iS = np.frombuffer(raw, dtype=np.float64, count=nM, offset=offset)
    offset += 8 * nM
    bevr_T = np.frombuffer(raw, dtype=np.float64, count=16 * n_init, offset=offset).reshape(
        n_init, 4, 4
    )
    offset += 8 * 16 * n_init
    bevr_te = np.frombuffer(raw, dtype=np.float64, count=n_init, offset=offset)
    offset += 8 * n_init
    bevr_re = np.frombuffer(raw, dtype=np.float64, count=n_init, offset=offset)
    offset += 8 * n_init
    bevr_corr = np.frombuffer(raw, dtype=np.float64, count=n_init, offset=offset)
    offset += 8 * n_init
    bevr_ms = np.frombuffer(raw, dtype=np.float64, count=n_init, offset=offset)
    offset += 8 * n_init
    bevr_valid = np.frombuffer(raw, dtype=np.int32, count=n_init, offset=offset)
    return dict(
        name=os.path.basename(path)[:-4],
        scene=os.path.basename(path).split("_")[1],
        scans=int(os.path.basename(path).split("_")[2].replace("scan", "")),
        target=target,
        source=source,
        T_gt=T_gt,
        inits=inits,
        intensity_target=iT,
        intensity_source=iS,
        bevr_T=bevr_T,
        bevr_te=bevr_te,
        bevr_re=bevr_re,
        corr=bevr_corr,
        bevr_ms=bevr_ms,
        bevr_valid=bevr_valid,
    )


def pose_error(T_est, T_gt):
    """Translation [m] and rotation [deg] of T_gt^-1 T_est."""
    delta = np.linalg.inv(T_gt) @ T_est
    te = float(np.linalg.norm(delta[:3, 3]))
    cos = (np.trace(delta[:3, :3]) - 1.0) / 2.0
    re = math.degrees(math.acos(max(-1.0, min(1.0, cos))))
    return te, re


def run_small_gicp(case, method, downsample, max_corr, max_iterations):
    import small_gicp

    target = np.ascontiguousarray(case["target"].T, dtype=np.float64)
    source = np.ascontiguousarray(case["source"].T, dtype=np.float64)
    out = []
    for init in case["inits"]:
        start = time.perf_counter()
        result = small_gicp.align(
            target,
            source,
            np.array(init, dtype=np.float64),
            registration_type=method,
            downsampling_resolution=downsample,
            max_correspondence_distance=max_corr,
            num_threads=1,
            max_iterations=max_iterations,
            rotation_epsilon=1e-4,
            translation_epsilon=1e-6,
        )
        elapsed = (time.perf_counter() - start) * 1000.0
        out.append((np.asarray(result.T_target_source), elapsed))
    return out


def run_kiss_icp(case):
    import kiss_icp.kiss_icp as kiss_module
    from kiss_icp.config import load_config

    config = load_config(None)
    config.data.max_range = 60.0
    config.data.min_range = 0.0
    config.data.deskew = False
    for name, value in (("voxel_size", 0.5), ("max_num_iterations", 60)):
        if hasattr(config.data, name):
            setattr(config.data, name, value)
        if hasattr(config.mapping, name):
            setattr(config.mapping, name, value)
    for name, value in (("voxel_size", 0.5), ("max_num_iterations", 60), ("convergence_criterion", 1e-4)):
        if hasattr(config.mapping, name):
            setattr(config.mapping, name, value)

    target = np.ascontiguousarray(case["target"].T, dtype=np.float64)
    source = np.ascontiguousarray(case["source"].T, dtype=np.float64)
    odometry = kiss_module.KissICP(config)
    start = time.perf_counter()
    stamps_target = np.zeros(len(case["target"][0]), dtype=np.float64)
    stamps_source = np.zeros(len(case["source"][0]), dtype=np.float64)
    # KISS-ICP returns (raw_frame, registration_frame); the pose is `last_pose`
    # = T_world_lidar. The first call seeds the local map with the target, so the
    # second call's pose *is* T_target_source.
    odometry.register_frame(target, stamps_target)
    T_first = np.array(odometry.last_pose, dtype=np.float64)
    odometry.register_frame(source, stamps_source)
    T_second = np.array(odometry.last_pose, dtype=np.float64)
    elapsed = (time.perf_counter() - start) * 1000.0
    # KISS-ICP returns T_world_lidar; the pair ground truth is T_target_source.
    T = np.linalg.inv(T_first) @ T_second
    return T, elapsed


def main():
    directory = sys.argv[1] if len(sys.argv) > 1 else "/tmp/bench_pairs"
    paths = sorted(glob.glob(os.path.join(directory, "*.bin")))
    if not paths:
        sys.exit(f"no .bin files in {directory}; run dump_pairs first")

    downsample = float(os.environ.get("GICP_DOWNSAMPLE", "0.25"))
    max_corr = float(os.environ.get("GICP_MAX_CORR", "1.0"))
    max_iterations = int(os.environ.get("GICP_ITERS", "60"))

    records = []
    for path in paths:
        case = read_case(path)
        for k, init_name in enumerate(INIT_NAMES):
            te, re = pose_error(case["bevr_T"][k], case["T_gt"])
            records.append(
                dict(case=case["name"], scene=case["scene"], scans=case["scans"], init=k,
                     method="BIEVR (this work)", te=te, re=re, ms=case["bevr_ms"][k],
                     success=bool(case["bevr_valid"][k]))
            )

        variants = (("GICP", 1.0, "GICP (small_gicp, 1 m gate)"),
                    ("GICP", 3.0, "GICP (small_gicp, 3 m gate)"),
                    ("PLANE_ICP", 1.0, "point-to-plane ICP"))
        for method, gate, label in variants:
            try:
                results = run_small_gicp(case, method, downsample, gate, max_iterations)
            except Exception as error:  # pragma: no cover - reference not installed
                print(f"<!-- {label} failed on {case['name']}: {error} -->", file=sys.stderr)
                continue
            for k, (T, ms) in enumerate(results):
                te, re = pose_error(T, case["T_gt"])
                records.append(dict(case=case["name"], scene=case["scene"], scans=case["scans"],
                                    init=k, method=label, te=te, re=re, ms=ms,
                                    success=(te < 0.1 and re < 0.5)))

        try:
            T, ms = run_kiss_icp(case)
        except Exception as error:  # pragma: no cover
            print(f"<!-- KISS-ICP failed on {case['name']}: {error} -->", file=sys.stderr)
            T = None
        if T is not None:
            te, re = pose_error(T, case["T_gt"])
            records.append(dict(case=case["name"], scene=case["scene"], scans=case["scans"],
                                init=2, method="KISS-ICP (official)", te=te, re=re, ms=ms,
                                success=(te < 0.1 and re < 0.5)))

    methods = ["BIEVR (this work)", "GICP (small_gicp, 1 m gate)",
               "GICP (small_gicp, 3 m gate)", "point-to-plane ICP", "KISS-ICP (official)"]
    print("# BIEVR vs GICP / ICP / KISS-ICP\n")
    print(f"{len(paths)} cases, identical clouds and initial guesses for every method. "
          f"GICP/ICP: small_gicp {_version('small_gicp')}, downsampling {downsample} m, "
          f"max correspondence {max_corr} m, {max_iterations} iterations, 1 thread. "
          f"KISS-ICP: {_version('kiss_icp')}, voxel 0.5 m (no initial guess - it is an "
          "odometry filter).\n")
    print("Success = translation error < 100 mm **and** rotation error < 0.5 deg.\n")

    for init_index, init_name in enumerate(INIT_NAMES):
        print(f"\n## Initial guess: {init_name}\n")
        header = ("| scene | target | " + " | ".join(f"{m} ok / mean te | mean re" for m in methods))
        print(header)
        print("|---|---|" + "---|" * (2 * len(methods)))
        for scene in ["park", "street", "multibuilding", "industrial", "corridor", "openfield"]:
            for scans in (1, 5):
                row = [scene, f"{scans} scan" if scans == 1 else f"{scans} scans"]
                for method in methods:
                    subset = [r for r in records if r["scene"] == scene and r["scans"] == scans
                              and r["method"] == method and r["init"] == init_index]
                    if not subset:
                        row.append("-")
                        continue
                    ok = sum(1 for r in subset if r["success"])
                    mean_te = 1000.0 * sum(r["te"] for r in subset) / len(subset)
                    mean_re = sum(r["re"] for r in subset) / len(subset)
                    row.append(f"{ok}/{len(subset)} / {mean_te:.1f} mm / {mean_re:.2f} deg")
                print("| " + " | ".join(row) + " |")

    print("\n## Runtime (mean over all cases, single thread)\n")
    print("| method | mean [ms] | median [ms] |")
    print("|---|---|---|")
    for method in methods:
        subset = [r["ms"] for r in records if r["method"] == method]
        if not subset:
            continue
        subset = np.array(subset)
        print(f"| {method} | {subset.mean():.0f} | {np.median(subset):.0f} |")

    print("\n## Overall\n")
    print("| method | successes | mean te [mm] | max te [mm] | mean re [deg] |")
    print("|---|---|---|---|---|")
    for method in methods:
        subset = [r for r in records if r["method"] == method]
        if not subset:
            continue
        ok = sum(1 for r in subset if r["success"])
        te = np.array([r["te"] for r in subset]) * 1000.0
        re = np.array([r["re"] for r in subset])
        print(f"| {method} | {ok}/{len(subset)} | {te.mean():.1f} | {te.max():.1f} | {re.mean():.2f} |")

    with open(os.path.join(directory, "records.csv"), "w", encoding="utf-8") as handle:
        handle.write("case,scene,scans,init,method,te_m,re_deg,ms,success\n")
        for r in records:
            handle.write(f"{r['case']},{r['scene']},{r['scans']},{r['init']},{r['method']},"
                         f"{r['te']:.6f},{r['re']:.6f},{r['ms']:.3f},{int(r['success'])}\n")


def _version(module_name):
    """Version of an installed distribution, falling back to the module attribute."""
    try:
        import importlib.metadata

        return importlib.metadata.version(module_name.replace("_", "-"))
    except Exception:
        pass
    try:
        module = __import__(module_name)
        return getattr(module, "__version__", "?")
    except Exception:
        return "?"


if __name__ == "__main__":
    main()
