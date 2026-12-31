#!/usr/bin/env python3
"""Build and run 3DGR policy tests against the actual in-tree headers."""
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src"


def main():
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    clean = {k: v for k, v in os.environ.items() if not k.startswith("MYGR_")}
    joint = dict(clean, MYGR_PIN3D_NO_SHARING="1", MYGR_FLOW="timing3d",
                 MYGR_P17_P1CLUSTER="0", MYGR_P17_CEFF2="1")
    with tempfile.TemporaryDirectory(prefix="openroad-3dgr-") as tmp:
        for name in ("joint_hbt", "joint_zero_tns", "joint_local_access",
                     "joint_rc", "joint_incremental", "upstream/coreflow_initial_tree_test",
                     "upstream/grouped_logical_rc_test"):
            source = HERE / (name + ".cpp")
            binary = Path(tmp) / source.stem
            subprocess.run([*compiler, "-std=c++20", "-O0", "-I", SRC, "-I", SRC / "f3dgr",
                            source, "-o", binary], cwd=tmp, check=True)
            env = clean if name.startswith("upstream/") else joint
            subprocess.run([binary], cwd=tmp, env=env, check=True)
            print("PASS", source.name, flush=True)


if __name__ == "__main__":
    main()
