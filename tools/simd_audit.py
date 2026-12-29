#!/usr/bin/env python3
"""Inspect compiled Flowspan solver binaries for SIMD vectorization (AVX-512 / AVX2 / FMA / SSE)."""

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

HOT_TARGETS = [
    ("LbmSolver::step", "src/lbm/CMakeFiles/lbm_core.dir/solver.cpp.o", r"LbmSolver::step"),
    ("LbmPeer::step", "src/lbm/CMakeFiles/lbm_core.dir/peer.cpp.o", r"LbmPeer::step"),
    ("FLIP/APIC P2G & G2P", "src/flip/CMakeFiles/flip_core.dir/transfer.cpp.o", r"transfer_component|gather|transfer_particles|transfer_grid"),
    ("Simulation (advect/collide/grav)", "src/flip/CMakeFiles/flip_core.dir/simulation.cpp.o", r"advect_particles|collide_with_box|apply_gravity"),
    ("Pressure projection (CG)", "src/flip/CMakeFiles/flip_core.dir/deposited_mass_projection.cpp.o", r"project_deposited_mass"),
    ("Vorticity confinement", "src/flip/CMakeFiles/flip_core.dir/vorticity.cpp.o", r"apply_vorticity_confinement"),
    ("WindWater coupling", "src/coupling/CMakeFiles/sim_coupling_wind_water.dir/wind_water.cpp.o", r"apply_air_drag|sync_.*water_to_air"),
]

# x86-64 FP instruction regexes (AT&T syntax from objdump -d -C).
RE_SCALAR_FP = re.compile(r"\b(v?(?:add|sub|mul|div|sqrt|min|max|fmadd|fmsub|fnmadd|fnmsub|comi|ucomi|mov)[a-z0-9]*(?:ss|sd))\b")
RE_PACKED_FP = re.compile(r"\b(v?(?:add|sub|mul|div|sqrt|min|max|fmadd|fmsub|fnmadd|fnmsub|rcp|rsqrt|and|or|xor|blend|perm|shuf|unpack|broadcast|gather|mova|movu)[a-z0-9]*(?:ps|pd))\b")
RE_FMA = re.compile(r"\bv?f[n]?m(?:add|sub)[0-9]{3}(?:ps|pd|ss|sd)\b")


def detect_host_simd() -> str:
    try:
        out = subprocess.check_output(["lscpu"], text=True)
        flags = ""
        for line in out.splitlines():
            if line.lower().startswith("flags:"):
                flags = line.split(":", 1)[1].lower().split()
                break
        if "avx512f" in flags:
            return "AVX-512 (zmm, 512-bit)"
        if "avx2" in flags and "fma" in flags:
            return "AVX2 + FMA (ymm, 256-bit)"
        if "avx" in flags:
            return "AVX (ymm, 256-bit)"
        if "sse4_2" in flags:
            return "SSE4.2 (xmm, 128-bit)"
    except Exception:
        pass
    return "unknown"


def analyze_object(obj_path: Path, symbol_regex: str) -> dict:
    if not obj_path.exists():
        return {"missing": True}
    out = subprocess.check_output(["objdump", "-d", "-C", str(obj_path)], text=True)
    sym_re = re.compile(symbol_regex)
    in_func = False
    stats = {"zmm": 0, "ymm": 0, "packed_fp": 0, "scalar_fp": 0, "fma": 0, "total_insns": 0}
    for line in out.splitlines():
        if line.endswith(">:"):
            in_func = bool(sym_re.search(line))
            continue
        if not in_func:
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        asm = parts[2].strip()
        stats["total_insns"] += 1
        if "%zmm" in asm:
            stats["zmm"] += 1
        elif "%ymm" in asm:
            stats["ymm"] += 1
        if RE_FMA.search(asm):
            stats["fma"] += 1
        if RE_PACKED_FP.search(asm):
            stats["packed_fp"] += 1
        elif RE_SCALAR_FP.search(asm):
            stats["scalar_fp"] += 1
    return stats


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", default="build/native-release", help="CMake build directory")
    parser.add_argument("--configure", action="store_true", help="Configure and build native-release before auditing")
    args = parser.parse_args()

    build_dir = ROOT / args.build_dir
    if args.configure or not build_dir.exists():
        subprocess.run(
            [
                "cmake", "-S", str(ROOT), "-B", str(build_dir),
                "-DCMAKE_BUILD_TYPE=Release",
                "-DFLIP_NATIVE=ON",
                "-DFLIP_BUILD_VIEWER=OFF",
                "-DFLIP_BUILD_MPI=OFF",
            ],
            check=True,
        )
        subprocess.run(
            ["cmake", "--build", str(build_dir), "--target", "flip_core", "lbm_core", "sim_coupling_wind_water", "-j"],
            check=True,
        )

    print(f"Host SIMD ISA : {detect_host_simd()}")
    print(f"Build dir     : {build_dir}\n")
    header = f"{'Hot Kernel':<34} {'ZMM':>5} {'YMM':>6} {'PackedFP':>9} {'ScalarFP':>9} {'FMA':>6} {'Packed%':>8}"
    print(header)
    print("-" * len(header))
    found = 0
    for label, rel_obj, pattern in HOT_TARGETS:
        s = analyze_object(build_dir / rel_obj, pattern)
        if s.get("missing"):
            print(f"{label:<34}  (object not built: {rel_obj})")
            continue
        found += 1
        fp_total = s["packed_fp"] + s["scalar_fp"]
        pct = (100.0 * s["packed_fp"] / fp_total) if fp_total else 0.0
        flag = "  <-- SCALAR" if fp_total > 20 and pct < 15.0 else ""
        print(f"{label:<34} {s['zmm']:>5} {s['ymm']:>6} {s['packed_fp']:>9} {s['scalar_fp']:>9} {s['fma']:>6} {pct:>7.1f}%{flag}")
    if found == 0:
        print(
            f"Error: none of the target object files were found in {build_dir}",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
