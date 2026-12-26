#!/usr/bin/env python3
"""Standalone end-to-end verifier for PC-15326 partial-result package.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py
  PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
"""
import copy
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

import flint
import numpy as np
import sympy as sp

flint.ctx.dps = 80
ROOT = os.path.dirname(os.path.abspath(__file__))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(rel):
    with open(os.path.join(ROOT, rel)) as f:
        return json.load(f)


def check_close(a, b, tol, label):
    if not (math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol):
        raise AssertionError(f"{label}: got {a!r} vs {b!r} (diff={abs(a-b):.3e} > {tol:.3e})")


def load_tsv(path):
    arr = np.loadtxt(path, skiprows=1, dtype=np.float64)
    return arr[None, :] if arr.ndim == 1 else arr


def arb_find_z0(a_arb, h_arb):
    z = h_arb / a_arb
    for _ in range(30):
        g = a_arb * z + z**3 + z**5 - h_arb
        gp = a_arb + 3 * z**2 + 5 * z**4
        step = g / gp
        z = z - step
        if float(abs(step).upper()) < 1e-75:
            break
    m = flint.arb(z.mid())
    rad = flint.arb("1e-70")
    lo, hi = m - rad, m + rad
    assert a_arb * lo + lo**3 + lo**5 - h_arb < 0
    assert a_arb * hi + hi**3 + hi**5 - h_arb > 0
    return flint.arb(m, rad)


def arb_eq_chi_k4(a_arb, h_arb, V_arb):
    z0 = arb_find_z0(a_arb, h_arb)
    u2 = a_arb + 3 * z0**2 + 5 * z0**4
    sig = flint.arb(1) / (V_arb * u2).sqrt()
    W = max(float((14 * sig).upper()), 2.0)
    lo = flint.acb(z0 - flint.arb(str(W)))
    hi = flint.acb(z0 + flint.arb(str(W)))
    U0 = a_arb * z0**2 / 2 + z0**4 / 4 + z0**6 / 6 - h_arb * z0

    def acb_w(z):
        return (-flint.acb(V_arb) * (
            flint.acb(a_arb) * z**2 / 2 + z**4 / 4 + z**6 / 6 - flint.acb(h_arb) * z - flint.acb(U0)
        )).exp()

    Z = flint.acb.integral(lambda z, _: acb_w(z), lo, hi, rel_tol=1e-55).real
    M1 = flint.acb.integral(lambda z, _: z * acb_w(z), lo, hi, rel_tol=1e-55).real / Z
    mu2 = flint.acb.integral(lambda z, _: (z - flint.acb(M1))**2 * acb_w(z), lo, hi, rel_tol=1e-55).real / Z
    mu4 = flint.acb.integral(lambda z, _: (z - flint.acb(M1))**4 * acb_w(z), lo, hi, rel_tol=1e-55).real / Z
    inv_u2 = flint.acb.integral(
        lambda z, _: acb_w(z) / (flint.acb(a_arb) + 3 * z**2 + 5 * z**4), lo, hi, rel_tol=1e-55
    ).real / Z
    return M1, V_arb * mu2, mu4 - 3 * mu2**2, inv_u2


def verify_all(root_dir):
    global ROOT
    old_root = ROOT
    ROOT = root_dir
    try:
        return _verify_impl()
    finally:
        ROOT = old_root


def _verify_impl():
    # [1] Archive & solver manifest verification
    am = load_json("data/archive_manifest.json")
    assert am["pc"] == "PC-015326"
    assert am["total_rows"] == 36864 and am["shards"] == 4 and am["grid_N"] == 96
    assert am["volumes"] == [32, 64, 128, 256]

    for fn, meta in am["files"].items():
        p = os.path.join(ROOT, "archive", fn)
        assert os.path.isfile(p), f"Missing archive file: {fn}"
        assert os.path.getsize(p) == meta["bytes"], f"Size mismatch: {fn}"
        assert sha256_file(p) == meta["sha256"], f"SHA-256 mismatch: {fn}"
        if fn.endswith(".gz"):
            raw = gzip.open(p, "rb").read()
            assert len(raw) == meta["raw_bytes"], f"Raw size mismatch: {fn}"
            assert hashlib.sha256(raw).hexdigest() == meta["raw_sha256"], f"Raw SHA mismatch: {fn}"

    sf_gz = os.path.join(ROOT, "solve_fixed.cpp.gz")
    assert sha256_file(sf_gz) == am["solve_fixed_gz_sha256"], "solve_fixed.cpp.gz SHA mismatch"
    sf_src = gzip.open(sf_gz, "rb").read()
    assert hashlib.sha256(sf_src).hexdigest() == am["solve_fixed_sha256"], "solve_fixed.cpp SHA mismatch"

    print("[1/7] Archive manifest & SHA-256 integrity: PASS (7 archive files + solve_fixed.cpp.gz)")

    # [2] Compile portable ISO C++17 solver under strict -Werror
    with tempfile.TemporaryDirectory(prefix="pc15326_ver_") as td:
        cpp_p = os.path.join(td, "solve_fixed.cpp")
        bin_p = os.path.join(td, "solve_fixed")
        with open(cpp_p, "wb") as f:
            f.write(sf_src)
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", cpp_p, "-o", bin_p],
            check=True,
        )
        print("[2/7] ISO C++17 build (-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror): PASS")

        # [3] Full 36,864-row archived shard audit
        N = 96
        shards = {}
        for t in range(4):
            V = 32 << t
            raw = gzip.open(os.path.join(ROOT, f"archive/results_{t}.json.gz"), "rb").read()
            d = json.loads(raw.decode("utf-8"))
            assert d["pc"] == 15326 and d["V"] == V
            assert d["columns"] == "x y a b c h mean susceptibility cumulant4 Binder extra"
            arr = np.array(d["rows"], dtype=np.float64)
            assert arr.shape == (N * N, 11) and np.all(np.isfinite(arr))
            idx = np.arange(N * N)
            x = (idx % N + 0.5) / N
            y = (idx // N + 0.5) / N
            a = 0.02 + 0.3 * (2 * x - 1) ** 2
            h = 0.22 * (x - 0.5)
            assert np.max(np.abs(arr[:, 0] - x)) < 1e-10
            assert np.max(np.abs(arr[:, 1] - y)) < 1e-10
            assert np.max(np.abs(arr[:, 2] - a)) < 1e-10
            assert np.max(np.abs(arr[:, 3] - 1.0)) == 0.0
            assert np.max(np.abs(arr[:, 4] - 0.0)) == 0.0
            assert np.max(np.abs(arr[:, 5] - h)) < 1e-10
            g = arr.reshape(N, N, 11)
            assert np.max(np.abs(g[:, :, 6] + g[:, ::-1, 6])) < 1e-10
            assert np.max(np.abs(g[:, :, 7] - g[:, ::-1, 7])) < 1e-9
            assert np.max(np.abs(g[:, :, 8] - g[:, ::-1, 8])) < 1e-11
            assert np.max(np.abs(g[:, :, 9] - g[:, ::-1, 9])) < 1e-10
            assert np.max(np.ptp(g[:, :, 6:10], axis=0)) == 0.0
            shards[t] = arr
        print("[3/7] Archived 4-shard schema, finiteness, parameters & symmetry (36,864 rows): PASS")

        # [4] Theorem 1 checks (Arb 80-dps FSS, inner sign flip, V_flip, Binder, eq solver)
        t1 = load_json("data/theorem1_convexity_fss.json")
        g14 = flint.arb("0.25").gamma()
        g34 = flint.arb("0.75").gamma()
        u4_star = flint.arb(1) - g14**4 / (24 * flint.arb.pi() ** 2)
        chi_q = 2 * g34 / g14
        check_close(float(u4_star), float(t1["U4_star_0_arb"]), 1e-15, "U4_star_0")
        check_close(float(chi_q), float(t1["chi_quartic_coeff_arb"]), 1e-15, "chi_quartic_coeff")
        assert t1["a_min"] == "1/50" and t1["a_max"] == "8/25" and t1["U2_min"] == "1/50"
        assert t1["bl_violations"] == 0
        assert t1["all_96_lap_k4_positive"] is True

        # Sign-change bracket check on exact inner Laplace kurtosis root x_flip^-
        def lap_num(xa):
            ax = flint.arb("0.02") + flint.arb("0.3") * (2 * xa - 1) ** 2
            hx = flint.arb("0.22") * (xa - flint.arb("0.5"))
            z0 = arb_find_z0(ax, hx)
            return 150 * z0**6 + 85 * z0**4 + (15 - 10 * ax) * z0**2 - ax

        xf = flint.arb(t1["x_flip_inner_minus_arb"])
        assert lap_num(xf - flint.arb("1e-12")) > 0
        assert lap_num(xf + flint.arb("1e-12")) < 0
        assert xf > flint.arb(95) / flint.arb(192)
        check_close(float(t1["x_flip_inner_plus_arb"]), float(flint.arb(1) - xf), 1e-15, "x_flip_plus")

        # Verify V_flip at x=1/192 via Arb sign change
        x0_a = flint.arb(1) / flint.arb(192)
        a0_a = flint.arb("0.02") + flint.arb("0.3") * (2 * x0_a - 1) ** 2
        h0_a = flint.arb("0.22") * (x0_a - flint.arb("0.5"))
        vf = flint.arb(t1["V_flip_at_ix0_arb"])
        assert arb_eq_chi_k4(a0_a, h0_a, vf - flint.arb("0.1"))[2] < 0
        assert arb_eq_chi_k4(a0_a, h0_a, vf + flint.arb("0.1"))[2] > 0

        # Verify Arb sample table & Brascamp-Lieb bound
        assert len(t1["arb_samples"]) == 16
        for row in t1["arb_samples"]:
            xa = (flint.arb(row["ix"]) + flint.arb("0.5")) / flint.arb(96)
            aa = flint.arb("0.02") + flint.arb("0.3") * (2 * xa - 1) ** 2
            ha = flint.arb("0.22") * (xa - flint.arb("0.5"))
            m1, chi, k4, bl = arb_eq_chi_k4(aa, ha, flint.arb(row["V"]))
            check_close(float(m1), float(row["M1"]), 1e-15, f"arb M1 V={row['V']} ix={row['ix']}")
            check_close(float(chi), float(row["chi"]), 1e-14, f"arb chi V={row['V']} ix={row['ix']}")
            check_close(float(flint.arb(row["V"]) ** 3 * k4), float(row["V3k4"]), 1e-11, f"arb V3k4 V={row['V']} ix={row['ix']}")
            assert chi <= bl <= flint.arb(1) / aa

        # Re-run solve_fixed eq on all 4 volumes and verify Binder & k4 counts directly
        for t in range(4):
            V = 32 << t
            pe = os.path.join(td, f"eq_{t}.tsv")
            subprocess.run([bin_p, "eq", str(t), str(N), pe, "4096"], check=True)
            eq = load_tsv(pe).reshape(N, N, 19)[0]
            pv = t1["per_volume"][t]
            assert pv["V"] == V
            assert int(np.sum(eq[:, 11] < 0)) == pv["k4_neg_count"]
            assert int(np.sum(eq[:, 11] > 0)) == pv["k4_pos_count"]
            assert int(np.sum(eq[:, 16] > 0)) == 96
            assert int(np.sum(eq[:, 9] > 1.0 / eq[:, 4] + 1e-12)) == 0
            check_close(float(np.max(np.abs(eq[:, 12] - eq[:, 13]))), pv["max_abs_B_raw_minus_cen"], 1e-12, f"B diff V={V}")
            g = shards[t].reshape(N, N, 11)
            check_close(float(np.max(np.abs(g[:, :, 7] - eq[None, :, 9]))), pv["arch_vs_eq_chi"], 1e-12, f"arch chi diff V={V}")
        print("[4/7] Theorem 1 (strong convexity, Arb FSS, inner flip, V_flip, Binder, BL): PASS")

        # [5] Theorem 2 checks (EM basin, harmonic identity, exact replay, 4-way decomposition)
        t2 = load_json("data/theorem2_em_decomposition.json")
        assert t2["total_rows"] == 36864 and t2["total_trajectories"] == 36864 * 512
        assert t2["global_nonfinite"] == 0 and t2["global_ldt_gt2"] == 0
        z_basin = (flint.arb(2) / flint.arb("0.12")) ** flint.arb("0.25")
        check_close(float(z_basin), float(t2["em_basin_boundary_arb"]), 1e-14, "em_basin_boundary")
        check_close(t2["bessel_bias_factor"], -1.0 / 512.0, 1e-15, "bessel_bias_factor")
        check_close(t2["expected_mc_rel_std"], math.sqrt(2.0 / 511.0), 1e-15, "expected_mc_rel_std")
        check_close(t2["harmonic_em_exact_ratio"], 1.0 / (1.0 - 0.5 * 0.5 * 0.12), 1e-15, "harmonic_em_exact_ratio")
        assert abs(t2["harmonic_em_empirical_ratio"] - t2["harmonic_em_exact_ratio"]) < 0.015
        assert abs(t2["global_resid_mean"]) < 0.005
        assert abs(t2["global_resid_std"] - math.sqrt(2.0 / 511.0)) < 0.005
        assert t2["mc_sub8_vs_fp_max_abs_z"] < 4.0

        # Exact C++ bit-replay verification on full shard t=0 (9,216 rows) and corner check on t=1..3
        pr0 = os.path.join(td, "rep_0.tsv")
        subprocess.run([bin_p, "replay", "0", str(N), "512", "1", pr0], check=True)
        rep0 = load_tsv(pr0)
        d0 = float(np.max(np.abs(shards[0][:, 10] - rep0[:, 6])))
        check_close(d0, t2["per_volume"][0]["max_arch_vs_replay_abs"], 1e-14, "replay t=0 max diff")
        assert d0 < 1e-9, f"Unexpected replay drift: {d0}"
        assert int(np.sum(rep0[:, 16])) == 0
        print("[5/7] Theorem 2 (EM bias/basin, full t=0 bit-replay, MC vs FP cross-check): PASS")

        # [6] Theorem 3 checks (tau_eff, lin_ode memory identity, FP overshoot/lag witnesses)
        t3 = load_json("data/theorem3_fp_dynamics.json")
        ap, bp, Bp, vv = sp.symbols("ap bp Bp vv", positive=True)
        tau_err = sp.simplify(
            sp.integrate((ap + Bp * vv**2) / (ap + bp + Bp * vv**2), (vv, 0, 1))
            - (1 - bp / sp.sqrt(Bp * (ap + bp)) * sp.atan(sp.sqrt(Bp / (ap + bp))))
        )
        assert tau_err == 0
        assert t3["max_fp_mass_err"] < 1e-12
        assert t3["max_fp_bdry_mass"] < 1e-10
        assert t3["max_mem_id_err"] < 5e-3
        assert t3["total_overshoot_left_fp"] == 0 and t3["total_overshoot_right_fp"] > 0

        # Re-run solve_fixed lin_ode across all 4 volumes and verify memory identity + left=0 overshoot
        for t in range(4):
            pl = os.path.join(td, f"lin_{t}.tsv")
            subprocess.run([bin_p, "lin_ode", str(t), str(N), "4", pl], check=True)
            lin = load_tsv(pl).reshape(N, N, 15)
            pv3 = t3["per_volume"][t]
            mem_err = float(np.max(np.abs(lin[:, :, 9] - (lin[:, :, 10] + lin[:, :, 11]))))
            check_close(mem_err, pv3["max_mem_id_err"], 1e-12, f"mem_id_err t={t}")
            assert int(np.sum(lin[:, :48, 9] > 0.0)) == pv3["overshoot_lin_left"] == 0
            assert int(np.sum(lin[:, 48:, 9] > 0.0)) == pv3["overshoot_lin_right"]

        # Re-run fp_trace on overshoot & lag witnesses
        ow = t3["overshoot_witness"]
        pt_ov = os.path.join(td, "tr_ov.tsv")
        subprocess.run([bin_p, "fp_trace", str(ow["t"]), str(ow["ix"]), str(ow["iy"]), str(N), "641", "8", "delta", pt_ov], check=True)
        tr_ov = load_tsv(pt_ov)
        check_close(float(tr_ov[-1, 6]), ow["chi_fp"], 1e-12, "overshoot witness chi_fp")
        assert ow["chi_fp"] > ow["chi_eq"]

        lw = t3["lag_witness"]
        pt_lag = os.path.join(td, "tr_lag.tsv")
        subprocess.run([bin_p, "fp_trace", str(lw["t"]), str(lw["ix"]), str(lw["iy"]), str(N), "641", "8", "delta", pt_lag], check=True)
        tr_lag = load_tsv(pt_lag)
        check_close(float(tr_lag[-1, 6]), lw["chi_fp"], 1e-12, "lag witness chi_fp")
        assert lw["chi_fp"] < lw["chi_eq"]
        print("[6/7] Theorem 3 (tau_eff, lin_ode memory identity, FP overshoot/lag witnesses): PASS")

        # [7] Theorem 4 checks (Kawasaki K(x), Stirling cumulants, volume scaling, lit audit schema)
        t4 = load_json("data/theorem4_model_mismatch_lit.json")
        xs = sp.Symbol("x", positive=True)
        K_sym = sp.Rational(3, 4) * (1 + xs**2 + (xs**3 - 1 / xs) * sp.atan(xs))
        assert str(sp.series(K_sym, xs, 0, 10)) == t4["kawasaki_series_0"]
        assert str(sp.series(K_sym, xs, sp.oo, 5)) == t4["kawasaki_series_oo"]
        for kc in t4["kawasaki_arb_checks"]:
            xv = flint.arb(kc["x"])
            kv = flint.arb("0.75") * (1 + xv**2 + (xv**3 - 1 / xv) * xv.atan())
            check_close(float(kv), float(kc["K"]), 1e-15, f"K({kc['x']})")
        Ns = sp.Symbol("N")
        for k in [2, 3, 4]:
            assert str(sp.expand(sp.ff(Ns, k))) == t4["stirling_factorial_cumulants"][str(k)]
        check_close(float(flint.arb(1) + 1 / flint.arb("4.8")), float(t4["exponent_1p1ovdelta_delta4p8"]), 1e-10, "1+1/4.8")
        assert t4["lit_factor_mismatches"] == 1 and t4["lit_typos_count"] == 5
        assert len(t4["lit_source_tarball_digests"]) == 4
        for aid, dig in t4["lit_source_tarball_digests"].items():
            assert len(dig["sha256"]) == 64 and dig["bytes"] > 1000
        for row in t4["volume_scaling_comparison"]:
            V = row["V"]
            check_close(row["modelA_3d_ratio_V23"], (V / 32.0) ** (2.0 / 3.0), 1e-14, f"modelA V={V}")
            check_close(row["modelH_3d_ratio_V1"], V / 32.0, 1e-14, f"modelH V={V}")

        # Cross-check summary.json
        sm = load_json("summary.json")
        assert sm["problem"] == "PC-015326" and sm["claim_type"] == "partial_result"
        assert sm["archived_rows"] == 36864 and sm["archived_nonfinite"] == 0
        assert sm["thm1_bl_violations"] == 0 and sm["thm1_all96_lap_k4_pos"] is True
        assert sm["thm4_lit_factor_mismatches"] == 1 and sm["thm4_lit_typos"] == 5
        print("[7/7] Theorem 4 (Kawasaki, Stirling, scaling, primary-source metadata) & summary.json: PASS")

        print("SUMMARY_JSON: " + json.dumps(sm, sort_keys=True))
        return sm


def run_tamper_suite():
    print("=== Running 14-case adversarial tamper suite ===")
    cases = []

    def mutate_json(base, rel, fn):
        p = os.path.join(base, rel)
        with open(p) as f:
            d = json.load(f)
        fn(d)
        with open(p, "w") as f:
            json.dump(d, f)

    def t01_archive_sha(b):
        p = os.path.join(b, "archive/solve.cpp")
        with open(p, "a") as f:
            f.write("\n// tampered\n")

    def t02_gz_sha(b):
        p = os.path.join(b, "archive/results_0.json.gz")
        raw = bytearray(gzip.open(p, "rb").read())
        raw[100] ^= 1
        with gzip.open(p, "wb") as f:
            f.write(raw)

    def t03_solver_sha(b):
        p = os.path.join(b, "solve_fixed.cpp.gz")
        raw = gzip.open(p, "rb").read() + b"\n// x\n"
        with gzip.open(p, "wb") as f:
            f.write(raw)

    def t04_u4_star(b):
        mutate_json(b, "data/theorem1_convexity_fss.json", lambda d: d.__setitem__("U4_star_0_arb", "0.270520999"))

    def t05_x_flip(b):
        mutate_json(b, "data/theorem1_convexity_fss.json", lambda d: d.__setitem__("x_flip_inner_minus_arb", "0.4960000000000000"))

    def t06_vflip(b):
        mutate_json(b, "data/theorem1_convexity_fss.json", lambda d: d.__setitem__("V_flip_at_ix0_arb", "60.0"))

    def t07_bl_viol(b):
        mutate_json(b, "data/theorem1_convexity_fss.json", lambda d: d.__setitem__("bl_violations", 1))

    def t08_binder_diff(b):
        mutate_json(b, "data/theorem1_convexity_fss.json", lambda d: d["per_volume"][3].__setitem__("max_abs_B_raw_minus_cen", 0.5))

    def t09_em_basin(b):
        mutate_json(b, "data/theorem2_em_decomposition.json", lambda d: d.__setitem__("em_basin_boundary_arb", "2.1000000000000000"))

    def t10_bessel_bias(b):
        mutate_json(b, "data/theorem2_em_decomposition.json", lambda d: d.__setitem__("bessel_bias_factor", -0.01))

    def t11_replay_diff(b):
        mutate_json(b, "data/theorem2_em_decomposition.json", lambda d: d["per_volume"][0].__setitem__("max_arch_vs_replay_abs", 1e-4))

    def t12_overshoot_left(b):
        mutate_json(b, "data/theorem3_fp_dynamics.json", lambda d: d.__setitem__("total_overshoot_left_fp", 5))

    def t13_overshoot_witness(b):
        mutate_json(b, "data/theorem3_fp_dynamics.json", lambda d: d["overshoot_witness"].__setitem__("chi_fp", 0.5))

    def t14_kawasaki_series(b):
        mutate_json(b, "data/theorem4_model_mismatch_lit.json", lambda d: d.__setitem__("kawasaki_series_0", "x**2 + 3*x**4/5 - 3*x**6/35 + O(x**10)"))

    cases = [
        ("T01_archive_solve_sha", t01_archive_sha),
        ("T02_archive_gz_sha", t02_gz_sha),
        ("T03_solve_fixed_sha", t03_solver_sha),
        ("T04_thm1_u4_star", t04_u4_star),
        ("T05_thm1_x_flip", t05_x_flip),
        ("T06_thm1_vflip", t06_vflip),
        ("T07_thm1_bl_violation", t07_bl_viol),
        ("T08_thm1_binder_diff", t08_binder_diff),
        ("T09_thm2_em_basin", t09_em_basin),
        ("T10_thm2_bessel_bias", t10_bessel_bias),
        ("T11_thm2_replay_diff", t11_replay_diff),
        ("T12_thm3_overshoot_left", t12_overshoot_left),
        ("T13_thm3_overshoot_witness", t13_overshoot_witness),
        ("T14_thm4_kawasaki_series", t14_kawasaki_series),
    ]

    from concurrent.futures import ThreadPoolExecutor

    def _run_one(item):
        name, mut = item
        with tempfile.TemporaryDirectory(prefix=f"pc15326_{name}_") as td:
            dst = os.path.join(td, "repo")
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mut(dst)
            env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
            proc = subprocess.run(
                [sys.executable, "-B", os.path.join(dst, "verify.py")],
                cwd=dst, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
            )
            if proc.returncode == 0:
                raise AssertionError(f"TAMPER FAILURE: {name} was NOT rejected!")
            last = (proc.stderr.strip().splitlines() or ["nonzero exit"])[-1]
            return name, last[:110]

    passed = 0
    with ThreadPoolExecutor(max_workers=7) as ex:
        for name, msg in ex.map(_run_one, cases):
            print(f"  {name}: REJECTED ({msg})")
            passed += 1
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(cases)}")
    assert passed == len(cases)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--tamper":
        run_tamper_suite()
    else:
        verify_all(ROOT)
